#include "v50/hydro.hpp"
#include <iostream>
#include <stdexcept>
int main(int argc,char** argv) {
    try {
        std::filesystem::path input,output,library;
        for(int i=1;i<argc;++i) {
            const std::string key=argv[i];
            if(key=="--help") {std::cout<<"v50_hydro --case DIRECTORY --output NEW_DIRECTORY [--epanet-library PATH]\n";return 0;}
            if(i+1>=argc)throw std::runtime_error("Missing value for "+key);
            if(key=="--case")input=argv[++i];
            else if(key=="--output")output=argv[++i];
            else if(key=="--epanet-library")library=argv[++i];
            else throw std::runtime_error("Unknown option: "+key);
        }
        if(input.empty()||output.empty())throw std::runtime_error("--case and --output are required");
        return v50::run_hydro_case(input,output,library);
    } catch(const std::exception& e) {std::cerr<<"v50_hydro: "<<e.what()<<'\n';return 1;}
}
