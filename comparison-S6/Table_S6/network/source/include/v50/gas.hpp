#pragma once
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
struct Options {
    bool explicit_moc=false; // Benchmark-only fixed-grid linear-foot MOC, C <= 1.
    double dt=0,duration=1,temperature=283.15,molar_mass=.01604,max_mach=.3;
    int reaches=20,max_iterations=60;
    double absolute_tolerance=1e-9,relative_tolerance=1e-10; // kg/s residuals
    double gas_constant=universal_gas_constant; // J/(mol K); explicit reference-code constant matching.
};
struct Node {
    std::string id;
    Kind kind=Kind::Demand;
    double initial_pressure=5e6;
    Series boundary;
};
struct Pipe {
    std::string id,start,end;
    double length=1,diameter=.1,friction=0,initial_mass_flow=0;
    int reaches=0;
    // Empty means linear endpoint-pressure interpolation, not a steady solver.
    std::vector<double> initial_pressures;
};
// Zero-volume, mass-preserving link. This prescribed ratio model has no power,
// fuel, speed, or thermal equation. Reverse flow is rejected unless declared.
struct Compressor {
    std::string id,start,end;
    Series ratio;
    double initial_mass_flow=0;
    bool allow_reverse_flow=false;
};
struct Network {std::vector<Node> nodes;std::vector<Pipe> pipes;Options options;std::vector<Compressor> compressors;};
struct CompressorState {
    std::string id;
    double mass_flow=0,ratio=1,inlet_pressure=0,outlet_pressure=0;
};
struct State {
    std::string id;
    double area=0,dx=0,speed=0;
    std::vector<double> pressure,mass_flow;
};
struct Diagnostics {
    double time=0,dt=0,max_cfl=0,max_mach=0;
    std::size_t steps=0,global_unknowns=0;
    int last_newton_iterations=0;
    double max_characteristic_residual=0,max_endpoint_residual=0;
    double max_pressure_boundary_residual=0; // Pa; mass/characteristic residuals are kg/s.
    double max_compressor_pressure_residual=0; // Pa, cumulative |p_out-ratio*p_in|.
    double gas_mass=0; // Trapezoidal sum integral A*p/b^2 dx, kg.
    double boundary_mass_increment=0; // Last step: trapezoidal external mass flux, kg.
    double crossed_source_correction=0; // Last step: signed PRC physical-storage defect, kg.
    double physical_mass_residual=0,corrected_mass_residual=0; // Last step, kg.
    double max_abs_physical_mass_residual=0,max_abs_corrected_mass_residual=0;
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
private:
    struct Impl;
    Network net_;
    std::vector<State> state_;
    std::vector<CompressorState> compressors_;
    Diagnostics diag_;
    std::unique_ptr<Impl> impl_;
};
}
