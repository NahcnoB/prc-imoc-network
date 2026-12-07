#pragma once
#include "v50/gas.hpp"
#include <array>

namespace v50::gas {
struct CompositionPipeCandidate {
    std::vector<double> y,drho_y,m_old,m_fv,q_fv,w_fv;
};
struct CompositionCandidate {
    std::vector<CompositionPipeCandidate> pipes;
    std::vector<double> node_y;
    SpeciesDiagnostics diagnostics;
};
// Returns a complete candidate; never changes accepted hydraulic/composition state.
CompositionCandidate transport_composition(const Network&,const std::vector<State>&,
    const std::vector<CompressorState>&,const std::vector<double>& node_y,
    const std::vector<std::array<int,2>>& endpoints,
    const std::vector<std::array<int,2>>& compressor_endpoints,double time,double dt);
double hydrogen_inventory(const Network&,const std::vector<State>&);
double external_hydrogen_rate(const Network&,const std::vector<State>&,
    const std::vector<CompressorState>&,const std::vector<double>& node_y,
    const std::vector<std::array<int,2>>& endpoints,
    const std::vector<std::array<int,2>>& compressor_endpoints,double time);
}
