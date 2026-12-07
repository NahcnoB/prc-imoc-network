#pragma once
#include "v50/gas.hpp"
#include <filesystem>

namespace v50::gas {
struct InitialPipeAudit {
    std::string id;
    std::size_t cells=0;
    double max_discrete_momentum_residual_pa=0;
    double rms_discrete_momentum_residual_pa=0;
    double max_mass_flow_difference_kg_s=0;
};
struct InitialStateAudit {
    std::vector<InitialPipeAudit> pipes;
    double max_discrete_momentum_residual_pa=0;
    double max_junction_mass_residual_kg_s=0;
    double max_pressure_boundary_residual_pa=0;
    double max_compressor_pressure_residual_pa=0;
    double inventory_kg=0;
};
// Read-only diagnostic of the supplied t=0 state. Does not fit, rebalance,
// project onto discrete equilibrium, or advance time. A continuum steady
// profile can have nonzero discrete momentum residual without being invalid.
InitialStateAudit audit_initial_state(const Solver&);
void write_initial_audit(const InitialStateAudit&,const std::filesystem::path&);
}
