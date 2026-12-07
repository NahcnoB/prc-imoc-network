#pragma once
#include "v50/model.hpp"
#include <memory>

namespace v50 {
// A conservative staggered finite-volume spatial operator. This is deliberately
// NOT the original PRC crossed-characteristic source discretization.
enum class Gl2Method { ImplicitMidpoint, Midpoint=ImplicitMidpoint, GaussLegendre4 };
struct Gl2Diagnostics {
    double max_stage_scaled_residual=0;
    double max_endpoint_scaled_residual=0;
    double max_linear_scaled_residual=0;
    double physical_storage_change=0; // m^3, sum g A dx / a^2 times head change
    double integrated_external_inflow=0; // m^3, using the method's stage quadrature
    double physical_storage_residual=0; // m^3, storage change minus external inflow
    double cumulative_storage_residual=0;
    int last_newton_iterations=0, endpoint_newton_iterations=0;
    std::size_t stage_unknowns=0;
};
struct Gl2DeviceState {
    int id=0;
    double upstream_head=0,downstream_head=0,flow=0,conductance=1;
    bool non_return_closed=false;
};
class Gl2Solver {
public:
    explicit Gl2Solver(Network, Gl2Method method=Gl2Method::GaussLegendre4);
    ~Gl2Solver();
    Gl2Solver(const Gl2Solver&)=delete;
    Gl2Solver& operator=(const Gl2Solver&)=delete;
    void step(double dt);
    void run(const Observer& observer={});
    const Network& network() const {return net_;}
    const std::vector<PipeState>& state() const {return states_;}
    const Diagnostics& diagnostics() const {return diag_;}
    const Gl2Diagnostics& gl2_diagnostics() const {return gl2_diag_;}
    // Same order as network().nodes. Pipe interior heads follow only internally.
    const std::vector<double>& node_heads() const {return node_heads_;}
    const std::vector<std::vector<double>>& cell_flows() const {return cell_flows_;}
    const std::vector<Gl2DeviceState>& pump_state() const {return pumps_;}
    const std::vector<Gl2DeviceState>& resistance_valve_state() const {return valves_;}
    Gl2Method method() const {return method_;}
private:
    struct Impl;
    Network net_;
    Gl2Method method_;
    std::vector<PipeState> states_;
    std::vector<double> node_heads_;
    std::vector<std::vector<double>> cell_flows_;
    std::vector<Gl2DeviceState> pumps_,valves_;
    Diagnostics diag_;
    Gl2Diagnostics gl2_diag_;
    std::unique_ptr<Impl> p_;
    double base_dt_=0;
};
}
