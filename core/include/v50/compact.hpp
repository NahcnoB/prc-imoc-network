#pragma once
#include "v50/model.hpp"
#include <memory>

namespace v50 {
// Original PRC point H,Q and cell-average/difference operators. Friction uses
// a common temporal quadrature, replacing the original crossed-source term.
enum class CompactMethod { Trapezoidal, GaussLegendre4 };
// Both modes solve identical scaled Newton equations. Condensed eliminates
// each pipe's point flows and interior heads before the network linear solve.
enum class CompactStageSolve { Full, Condensed };
struct CompactDiagnostics {
    double max_stage_scaled_residual=0, max_endpoint_scaled_residual=0;
    double max_hidden_scaled_residual=0, max_linear_scaled_residual=0;
    double physical_storage_change=0, integrated_external_inflow=0;
    double physical_storage_residual=0, cumulative_storage_residual=0;
    double initial_projection_max_head_change=0, initial_projection_max_flow_change=0;
    double initial_projection_scaled_residual=0;
    double setup_seconds=0, initial_projection_seconds=0;
    double stage_seconds=0, endpoint_seconds=0;
    double stage_partition_seconds=0, local_elimination_seconds=0;
    double global_linear_seconds=0, local_recovery_seconds=0;
    int last_newton_iterations=0, endpoint_newton_iterations=0;
    std::size_t stage_unknowns=0, endpoint_unknowns=0;
    std::size_t stage_factorizations=0, endpoint_factorizations=0;
    std::size_t stage_regularity_factorizations=0;
    std::size_t global_stage_unknowns=0, max_pipe_stage_unknowns=0;
    std::size_t local_factorizations=0, global_factorizations=0;
};
struct CompactDeviceState {
    int id=0;
    double upstream_head=0,downstream_head=0,flow=0,conductance=1;
    bool non_return_closed=false;
};
class CompactSolver {
public:
    explicit CompactSolver(Network,CompactMethod method=CompactMethod::GaussLegendre4,
                           CompactStageSolve stage_solve=CompactStageSolve::Condensed);
    ~CompactSolver();
    CompactSolver(const CompactSolver&)=delete;
    CompactSolver& operator=(const CompactSolver&)=delete;
    void step(double dt);
    void run(const Observer& observer={});
    const Network& network() const {return net_;}
    const std::vector<PipeState>& state() const {return states_;}
    const Diagnostics& diagnostics() const {return diag_;}
    const CompactDiagnostics& compact_diagnostics() const {return compact_diag_;}
    const std::vector<double>& node_heads() const {return node_heads_;}
    const std::vector<CompactDeviceState>& pump_state() const {return pumps_;}
    const std::vector<CompactDeviceState>& resistance_valve_state() const {return valves_;}
    CompactMethod method() const {return method_;}
    CompactStageSolve stage_solve() const {return stage_solve_;}
private:
    struct Impl;
    Network net_;
    CompactMethod method_;
    CompactStageSolve stage_solve_;
    std::vector<PipeState> states_;
    std::vector<double> node_heads_;
    std::vector<CompactDeviceState> pumps_,valves_;
    Diagnostics diag_;
    CompactDiagnostics compact_diag_;
    std::unique_ptr<Impl> p_;
    double base_dt_=0;
};
}
