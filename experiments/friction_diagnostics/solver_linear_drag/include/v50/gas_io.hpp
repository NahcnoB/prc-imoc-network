#pragma once
#include "v50/gas.hpp"
#include <filesystem>

namespace v50::gas {
struct Case {
    Network network;
    std::string fluid,model="ideal_isothermal",eos_table_file;
    // Zero preserves every accepted step; positive intervals select accepted
    // solver states at/after each output time, never interpolated field states.
    double field_output_interval=0,node_output_interval=0;
};
Case read_case(const std::filesystem::path& directory);
int run_case(const std::filesystem::path& directory,const std::filesystem::path& output);
}
