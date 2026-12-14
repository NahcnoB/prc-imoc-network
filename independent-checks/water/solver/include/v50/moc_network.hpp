#pragma once
#include "v50/model.hpp"
#include <memory>

namespace v50 {
// Conventional explicit MOC interiors, with linear spatial interpolation to
// physical characteristic feet (CFL <= 1), and trapezoidal Darcy sources.
struct MocDiagnostics {
    double max_characteristic_residual=0; // m^3/s
    double max_boundary_scaled_residual=0;
    double max_linear_scaled_residual=0;
    double physical_storage_change=0,integrated_external_inflow=0;
    double physical_storage_residual=0,cumulative_storage_residual=0;
    int last_newton_iterations=0;
    std::size_t global_unknowns=0; // only heads/flows coupled by device edges
};
struct MocDeviceState {
    int id=0;
    double upstream_head=0,downstream_head=0,flow=0,conductance=1;
    bool non_return_closed=false;
};
class MocNetworkSolver {
public:
    explicit MocNetworkSolver(Network);
    ~MocNetworkSolver();
    MocNetworkSolver(const MocNetworkSolver&)=delete;
    MocNetworkSolver& operator=(const MocNetworkSolver&)=delete;
    void step(double dt);
    void run(const Observer& observer={});
    const Network& network() const {return net_;}
    const std::vector<PipeState>& state() const {return states_;}
    const Diagnostics& diagnostics() const {return diag_;}
    const MocDiagnostics& moc_diagnostics() const {return moc_diag_;}
    const std::vector<double>& node_heads() const {return node_heads_;}
    const std::vector<MocDeviceState>& pump_state() const {return pumps_;}
    const std::vector<MocDeviceState>& resistance_valve_state() const {return valves_;}
private:
    struct Impl;
    Network net_;
    std::vector<PipeState> states_;
    std::vector<double> node_heads_;
    std::vector<MocDeviceState> pumps_,valves_;
    Diagnostics diag_;
    MocDiagnostics moc_diag_;
    std::unique_ptr<Impl> p_;
    double base_dt_=0;
};
}
