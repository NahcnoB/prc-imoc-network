#include "v50/model.hpp"
#include "v50/prc.hpp"
#include "v50/research.hpp"
#include <iostream>
#include <chrono>
#include <filesystem>
#include <string>
#include <stdexcept>
int main(int argc,char** argv) {
    try {
        if(argc<2) {
            std::cout<<"Usage: v50 CASE_DIRECTORY [OUTPUT_DIRECTORY] [--options FILE] [--method explicit|prc]\n"
                     <<"       v50 --epanet MODEL.inp --transient CASE.cfg --output DIRECTORY [--method prc|explicit] [--epanet-library LIBRARY]\n"
                     <<"Reads V50 files in INPUT, DATABASE and IOCONV.txt. Existing case inputs are never modified.\n";
            return argc==1?0:2;
        }
        if(std::string(argv[1])=="--epanet") {
            std::filesystem::path inp,config,output,toolkit;std::string method="prc";
            for(int i=1;i<argc;++i) {
                const std::string arg=argv[i];
                if(i+1>=argc)throw std::runtime_error("Missing value for "+arg);
                const std::string value=argv[++i];
                if(arg=="--epanet")inp=value;
                else if(arg=="--transient")config=value;
                else if(arg=="--output")output=value;
                else if(arg=="--method")method=value;
                else if(arg=="--epanet-library")toolkit=value;
                else throw std::runtime_error("Unknown argument: "+arg);
            }
            if(inp.empty()||config.empty()||output.empty())throw std::runtime_error("EPANET mode requires --epanet, --transient and --output");
            return v50::run_epanet_case(inp,config,output,method,toolkit);
        }
        const std::filesystem::path input=argv[1];
        std::filesystem::path output=input/"OUTPUT_CPP",options;
        bool out_set=false;std::string method="explicit";
        for(int i=2;i<argc;++i) {
            const std::string arg=argv[i];
            if(arg=="--options"&&i+1<argc) options=argv[++i];
            else if(arg=="--method"&&i+1<argc) method=argv[++i];
            else if(!out_set&&arg.rfind("--",0)!=0) {output=arg;out_set=true;}
            else throw std::runtime_error("Unknown or incomplete argument: "+arg);
        }
        auto net=v50::read_legacy(input);
        if(!options.empty()) {v50::read_options(net,options);v50::validate_network(net);}
        const auto start=std::chrono::steady_clock::now();
        auto execute=[&](auto& solver) {
            for(const auto& warning:solver.network().warnings)std::cerr<<"warning: "<<warning<<'\n';
            v50::LegacyWriter writer(output,solver.network());
            solver.run([&](double t,const auto& state,const auto& d){writer.write(t,state,d);});
            writer.finish(solver.diagnostics());return solver.diagnostics();
        };
        v50::Diagnostics d;
        if(method=="explicit") {v50::Solver solver(std::move(net));d=execute(solver);}
        else if(method=="prc") {v50::PrcSolver solver(std::move(net));d=execute(solver);}
        else throw std::runtime_error("Method must be explicit or prc");
        const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<"Completed "<<d.steps<<" steps, t="<<d.time<<" s, CFL<="<<d.max_cfl
                 <<", junction residual<="<<d.max_junction_residual<<" m3/s\n"
                 <<"Wall time including output: "<<elapsed<<" s\nOutput: "<<output.string()<<'\n';
        return 0;
    } catch(const std::exception& e) {std::cerr<<"v50: "<<e.what()<<'\n';return 1;}
}
