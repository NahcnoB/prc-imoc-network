#pragma once
#include "v50/research.hpp"
namespace v50 {
// Explicitly replace named EPANET steady equivalent links with turbine edges.
// All remaining pipe heads/flows are preserved exactly. No initial re-solve.
void attach_turbines(EpanetImportResult&,const std::filesystem::path& case_directory);
int run_hydro_case(const std::filesystem::path& case_directory,
                   const std::filesystem::path& output,
                   const std::filesystem::path& toolkit={});
}
