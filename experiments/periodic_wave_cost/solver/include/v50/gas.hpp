#pragma once
#include "v50/gas_properties.hpp"
#include "v50/gas_mixture_properties.hpp"
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace v50::gas {
// SI throughout: absolute Pa, kg/s, K, kg/mol, m, s. Positive demand is withdrawal.
inline constexpr double universal_gas_constant=8.31446261815324;
struct Series {
    std::vector<double> times,values;
    double at(double time) const; // Linear interpolation; no extrapolation/clamping.
};
enum class Kind {Pressure,Demand};
// Experimental, fixed-composition material sampling. FrozenFoot is unchanged.
enum class PropertyUpdate {FrozenFoot,SharedCellOld,SharedCellMidpoint,SharedCellPredictorCorrector};
struct Options {
    double dt=0,duration=1,temperature=283.15,molar_mass=.01604,max_mach=.3;
    int reaches=20,max_iterations=60;
    double absolute_tolerance=1e-9,relative_tolerance=1e-10; // kg/s residuals
    double gas_constant=universal_gas_constant; // J/(mol K); explicit reference-code constant matching.
    bool explicit_moc=false; // Fixed-grid linear-foot MOC; fixed composition, CFL <= 1.
    bool include_gravity=false; // Linear elevation between each pipe's endpoint nodes.
    double gravity=9.81; // m/s^2; used only when include_gravity is true.
    PropertyUpdate property_update=PropertyUpdate::FrozenFoot;
    int max_property_iterations=30;
    double property_relative_tolerance=1e-12; // relative cell susceptibility change
    // Outer closure also requires characteristic change <= .05 * original mass residual tolerance.
};
struct Node {
    std::string id;
    Kind kind=Kind::Demand;
    double initial_pressure=5e6;
    Series boundary;
    double elevation=0; // m, common datum; appended to preserve aggregate initialization.
    double initial_y=0; // H2 mole fraction; used only by experimental mixture transport.
    Series supply_y; // Explicit composition for possible external inflow, covering the run.
};
enum class FrictionModel {Fixed,Colebrook};
struct Pipe {
    std::string id,start,end;
    double length=1,diameter=.1,friction=0,initial_mass_flow=0;
    int reaches=0;
    // Empty means linear endpoint-pressure interpolation, not a steady solver.
    std::vector<double> initial_pressures;
    FrictionModel friction_model=FrictionModel::Fixed;
    double roughness=0,dynamic_viscosity=1e-5,efficiency=1; // m, Pa s, effective Darcy f/efficiency
    std::vector<double> initial_y; // Experimental mixture path requires reaches+1 values.
};
// Zero-volume, mass-preserving link. This prescribed ratio model has no power,
// fuel, speed, or thermal equation. Reverse flow is rejected unless declared.
struct Compressor {
    std::string id,start,end;
    Series ratio;
    double initial_mass_flow=0;
    bool allow_reverse_flow=false;
};
struct Network {std::vector<Node> nodes;std::vector<Pipe> pipes;Options options;std::vector<Compressor> compressors;
    // Optional fixed-temperature/composition EOS. Null preserves legacy ideal gas_constant.
    std::shared_ptr<const IsothermalEOS> eos;
    std::shared_ptr<const MixtureIsothermalEOS> mixture_eos; // Opt-in; mutually exclusive with eos.
};
struct CompressorState {
    std::string id;
    double mass_flow=0,ratio=1,inlet_pressure=0,outlet_pressure=0;
};
struct State {
    std::string id;
    double area=0,dx=0,speed=0; // speed is max local isothermal speed for a real EOS
    std::vector<double> pressure,mass_flow;
    std::vector<double> y; // Empty in the unchanged fixed-composition path.
};
struct SpeciesDiagnostics {
    double hydrogen_mass=0,base_mass=0;
    std::size_t substeps=0;
    double max_outflow_cfl=0,max_advective_cfl=0,min_cell_mass=0;
    double external_mass_integral=0,external_h2_integral=0;
    double pipe_boundary_mass_integral=0,pipe_boundary_h2_integral=0;
    double junction_mass_imbalance=0,junction_h2_imbalance=0;
    double fv_mass_residual=0,fv_h2_residual=0;
    double mass_pressure_reset=0,h2_pressure_reset=0;
    double mass_quadrature_difference=0,h2_quadrature_difference=0;
    double mass_identity_residual=0,h2_identity_residual=0;
    double physical_h2_residual=0,cumulative_physical_h2_residual=0;
    double cumulative_external_h2_integral=0,cumulative_h2_pressure_reset=0,cumulative_h2_quadrature_difference=0;
    double cumulative_junction_h2_imbalance=0,cumulative_fv_h2_residual=0;
};
struct Diagnostics {
    double time=0,dt=0,max_cfl=0,max_mach=0;
    std::size_t steps=0,global_unknowns=0;
    int last_newton_iterations=0;
    double max_characteristic_residual=0,max_endpoint_residual=0;
    double max_pressure_boundary_residual=0; // Pa; mass/characteristic residuals are kg/s.
    double max_compressor_pressure_residual=0; // Pa, cumulative |p_out-ratio*p_in|.
    double gas_mass=0; // Trapezoidal sum integral A*rho(p) dx, kg.
    double boundary_mass_increment=0; // Last step: trapezoidal external mass flux, kg.
    double crossed_source_correction=0; // Last step: signed PRC friction+gravity source defect, kg.
    double nonlinear_density_correction=0,variable_foot_correction=0; // Last step, kg.
    bool has_prc_mass_identity=true; // False for interpolated MOC: corrected residual then equals physical residual.
    double physical_mass_residual=0,corrected_mass_residual=0; // Last step, kg.
    double max_abs_physical_mass_residual=0,max_abs_corrected_mass_residual=0;
    int last_property_iterations=0,max_property_iterations=0;
    std::size_t total_property_iterations=0,total_property_newton_iterations=0;
    double property_relative_residual=0,property_characteristic_residual=0;
    double max_property_relative_residual=0,max_property_characteristic_residual=0;
};
class Solver {
public:
    explicit Solver(Network);
    ~Solver();
    Solver(const Solver&)=delete;
    Solver& operator=(const Solver&)=delete;
    void step(double dt);
    void run(const std::function<void(const Solver&)>& observer={});
    const Network& network() const {return net_;}
    const std::vector<State>& state() const {return state_;}
    const std::vector<CompressorState>& compressor_state() const {return compressors_;}
    const std::vector<double>& node_pressures() const;
    const Diagnostics& diagnostics() const {return diag_;}
    const std::vector<double>& node_mole_fractions() const;
    const SpeciesDiagnostics& species_diagnostics() const {return species_;}
private:
    void step_shared(double dt);
    struct Impl;
    Network net_;
    std::vector<State> state_;
    std::vector<CompressorState> compressors_;
    Diagnostics diag_;
    SpeciesDiagnostics species_;
    std::unique_ptr<Impl> impl_;
};
}
