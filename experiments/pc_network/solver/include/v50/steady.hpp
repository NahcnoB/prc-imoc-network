#pragma once
#include "v50/model.hpp"

namespace v50 {
struct SteadyReport {
    int iterations=0;
    double max_mass_residual=0; // m^3/s, unknown-head nodes
    double max_head_residual=0; // m, pipe and open-valve energy equations
    double mass_tolerance=0, head_tolerance=0;
};
// Optional liquid-only initialization. The caller's original Network is unchanged.
// Throws on unsupported devices/pipe leaks, unanchored components, invalid input,
// failure to converge, or a final state below vapor pressure.
Network steady_initialize(Network network, SteadyReport* report=nullptr);
}
