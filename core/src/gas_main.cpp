#include "v50/gas_io.hpp"
#include <iostream>
#include <stdexcept>
#include <set>
int main(int argc,char** argv){
    try{
        if(argc==1||(argc==2&&std::string(argv[1])=="--help")){std::cout<<"Usage: v50_gas --case DIRECTORY --output NEW_DIRECTORY\nIsothermal PRC with ideal/tabulated EOS and explicit experimental binary-mixture transport; absolute pressure and mass flow in SI.\n";return 0;}
        std::filesystem::path input,output;std::set<std::string> seen;
        for(int i=1;i<argc;++i){const std::string key=argv[i];if(i+1>=argc||!seen.insert(key).second)throw std::runtime_error("Missing/duplicate argument: "+key);const std::string value=argv[++i];if(key=="--case")input=value;else if(key=="--output")output=value;else throw std::runtime_error("Unknown argument: "+key);}
        if(input.empty()||output.empty())throw std::runtime_error("--case and --output are required");
        return v50::gas::run_case(input,output);
    }catch(const std::exception& e){std::cerr<<"v50_gas: "<<e.what()<<'\n';return 1;}
}
