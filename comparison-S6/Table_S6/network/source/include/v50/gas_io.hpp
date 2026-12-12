#pragma once
#include "v50/gas.hpp"
#include <filesystem>

namespace v50::gas {
struct Case {Network network;std::string fluid;};
Case read_case(const std::filesystem::path& directory);
int run_case(const std::filesystem::path& directory,const std::filesystem::path& output);
}
