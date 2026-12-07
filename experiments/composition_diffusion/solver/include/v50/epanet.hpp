#pragma once
#include "v50/model.hpp"

namespace v50 {
struct EpanetImportOptions {
    // Required: EPANET INP does not specify transient wave speed.
    double wave_speed=0;
    std::filesystem::path toolkit_library;
    bool allow_hazen_williams_fixed_darcy=false;
    // Explicitly hold used time-varying demand/head patterns at EPANET t=0.
    bool freeze_patterns_at_start=false;
    // Explicit reproduction mode for the PTSNet benchmark model: fixed tank
    // heads, sqrt-pressure withdrawals, open TCV resistance edges and constant
    // speed three-point pump curves refitted through the EPANET operating point.
    // This is not general EPANET device/control translation.
    bool ptsnet_compatibility=false;
    // Reproduce pinned PTSNet period=0 (initH(0), nextH, runH, nextH).
    // This advances EPANET before its first hydraulic solve. It is NOT a normal
    // t=0 snapshot or an EPS integration. Requires ptsnet_compatibility.
    bool ptsnet_initial_advance=false;
    // Require the ordinary t=0 hydraulic solve and a steady-compatible imported
    // state: signed pipe/device head residual <= 1e-6 m, junction <= 1e-7 m3/s.
    // Retains raw near-zero toolkit flows instead of benchmark zeroing. Does
    // not run a separate steady initializer or repair the supplied heads/flows.
    bool require_initial_equilibrium=false;
};
struct EpanetId {
    int internal_id=0; // one-based toolkit index; never atoi(original_id)
    std::string original_id;
};
struct EpanetImportResult {
    Network network;
    std::vector<EpanetId> node_ids,pipe_ids;
    std::vector<EpanetId> pump_ids,valve_ids;
    std::filesystem::path source_input,toolkit_library;
    std::string source_flow_units,headloss_formula,source_fingerprint;
    std::string toolkit_report;
    std::vector<double> node_heads_m,node_demands_m3s;
    std::vector<double> toolkit_pipe_flows_m3s; // raw snapshot, before explicit benchmark normalization
    int toolkit_version=0;
    double hydraulic_time=0,relative_error=0,max_head_error_m=0;
    double max_flow_change_m3s=0,max_junction_balance_m3s=0;
    double max_pipe_momentum_head_residual_m=0,max_device_head_residual_m=0;
    bool initial_equilibrium_checked=false;
    // Save both source ID maps and the exact SI hydraulic snapshot used by the
    // transient solver. Does not rerun or alter the EPANET hydraulic solution.
    void write_metadata(const std::filesystem::path& directory) const;
};
// Uses the official EPANET 2.2 toolkit (runtime-loaded), solving its initial
// hydraulic state once and importing those heads, flows and actual demands.
// Existing V50 exports remain supported by read_legacy and are not recomputed.
EpanetImportResult read_epanet(const std::filesystem::path& inp,
                             const EpanetImportOptions& options);
}
