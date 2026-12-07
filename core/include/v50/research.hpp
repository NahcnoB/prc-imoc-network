#pragma once
#include "v50/epanet.hpp"
#include <map>

namespace v50 {
struct ResearchConfig {
    Options options;
    EpanetImportOptions epanet;
    std::map<std::string,int> pipe_reaches;
    std::map<std::string,double> pipe_wave_speeds;
    std::map<std::string,double> reservoir_port_elevations;
    std::map<std::string,DemandRamp> demand_ramps;
    bool allow_subvapor=false;
};
ResearchConfig read_research_config(const std::filesystem::path&);
void apply_research_config(EpanetImportResult&,const ResearchConfig&);
int run_epanet_case(const std::filesystem::path& inp,const std::filesystem::path& config,
                   const std::filesystem::path& output,const std::string& method,
                   const std::filesystem::path& toolkit={});
}
