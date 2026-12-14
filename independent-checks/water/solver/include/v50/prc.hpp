#pragma once
#include "v50/model.hpp"
#include <memory>

namespace v50 {
// Constant-wave-speed hydraulic-head form of Koo's pressure-referenced iMOC.
// This verified milestone supports single-phase fixed/quasi-steady friction.
struct PrcDiagnostics {
    double max_characteristic_residual=0; // m^3/s, reconstructed C+ and C- equations
    double max_turbine_flow_residual=0; // m^3/s, actual q minus map flow
    double max_turbine_rotor_torque_residual=0; // N m, discrete angular-momentum equation
    double max_turbine_rotor_energy_residual=0; // J, discrete rotor work/energy identity
    double max_pump_head_residual=0; // m, Hd-Hu minus constant-speed quadratic
    double max_closed_pump_flow_residual=0; // m^3/s, ideal non-return shutoff
    double max_valve_head_residual=0; // m, resistance law at nonzero conductance
    double max_closed_valve_flow_residual=0; // m^3/s, exact-shutoff condition
    int last_newton_iterations=0;
    std::size_t global_unknowns=0; // endpoint heads, valve flows, turbine flows and speeds
};
struct PrcDeviceState {
    int id=0;
    double upstream_head=0, downstream_head=0, flow=0;
    double conductance=1; // resistance valves only
    bool non_return_closed=false; // ideal pump non-return active set
};
class PrcSolver {
public:
    explicit PrcSolver(Network,bool compensated=false);
    ~PrcSolver();
    PrcSolver(const PrcSolver&)=delete;
    PrcSolver& operator=(const PrcSolver&)=delete;
    void run(const Observer& observer={});
    void step(double dt);
    const std::vector<PipeState>& state() const {return states_;}
    const Diagnostics& diagnostics() const {return diag_;}
    const PrcDiagnostics& prc_diagnostics() const {return prc_diag_;}
    const std::vector<TurbineState>& turbine_state() const {return turbine_states_;}
    const std::vector<PrcDeviceState>& pump_state() const {return pump_states_;}
    const std::vector<PrcDeviceState>& resistance_valve_state() const {return valve_states_;}
    const Network& network() const {return net_;}
private:
    struct Impl;
    Network net_;
    std::vector<PipeState> states_;
    std::vector<TurbineState> turbine_states_;
    std::vector<PrcDeviceState> pump_states_,valve_states_;
    Diagnostics diag_;
    PrcDiagnostics prc_diag_;
    std::unique_ptr<Impl> p_;
    double base_dt_=0;
    bool comp_=false;
};
}
