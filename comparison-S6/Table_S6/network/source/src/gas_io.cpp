#include "v50/gas_io.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace v50::gas {
namespace {
void check(bool ok,const std::string& message){if(!ok)throw std::runtime_error("Gas case: "+message);}
std::string trim(std::string s){const auto b=s.find_first_not_of(" \t\r\n");return b==s.npos?"":s.substr(b,s.find_last_not_of(" \t\r\n")-b+1);}
double number(const std::string& s){std::size_t n=0;double v=0;try{v=std::stod(s,&n);}catch(...){throw std::runtime_error("Gas case: invalid number: "+s);}check(n==s.size()&&std::isfinite(v),"invalid finite number: "+s);return v;}
int integer(const std::string& s){const double n=number(s);check(n>=0&&n<=1000000&&std::floor(n)==n,"invalid nonnegative integer: "+s);return static_cast<int>(n);}
std::vector<std::string> fields(const std::string& line){
    std::vector<std::string> row;std::string value;bool quoted=false,closed=false;
    for(std::size_t i=0;i<line.size();++i){const char c=line[i];
        if(quoted){if(c=='"'){if(i+1<line.size()&&line[i+1]=='"'){value+='"';++i;}else{quoted=false;closed=true;}}else value+=c;}
        else if(c==','){row.push_back(trim(value));value.clear();closed=false;}
        else if(c=='"'){check(value.empty()&&!closed,"misplaced CSV quote");quoted=true;}
        else{check(!closed||c==' '||c=='\t'||c=='\r',"text following closing CSV quote");value+=c;}
    }
    check(!quoted,"multiline/unterminated CSV quote");row.push_back(trim(value));return row;
}
using Rows=std::vector<std::vector<std::string>>;
Rows csv(const std::filesystem::path& path,const std::vector<std::string>& header){
    std::ifstream f(path);check(bool(f),"cannot read "+path.string());std::string line;check(bool(std::getline(f,line)),"empty "+path.string());check(fields(line)==header,"wrong header in "+path.string());Rows out;
    while(std::getline(f,line)){if(trim(line).empty())continue;auto row=fields(line);check(row.size()==header.size(),"wrong field count in "+path.string());out.push_back(std::move(row));}check(f.eof(),"read failure: "+path.string());return out;
}
std::string quoted(const std::string& s){std::string out="\"";for(char c:s){if(c=='"')out+='"';out+=c;}return out+'"';}
std::string json(const std::string& s){std::string out="\"";for(unsigned char c:s){if(c=='"'||c=='\\'){out+='\\';out+=c;}else if(c=='\n')out+="\\n";else if(c=='\r')out+="\\r";else if(c=='\t')out+="\\t";else if(c<32){std::ostringstream h;h<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c);out+=h.str();}else out+=c;}return out+'"';}
}
Case read_case(const std::filesystem::path& dir){
    Case c;auto& o=c.network.options;std::ifstream cfg(dir/"fluid.cfg");check(bool(cfg),"cannot read fluid.cfg");std::map<std::string,std::string> settings;std::string line;
    while(std::getline(cfg,line)){line=trim(line.substr(0,line.find('#')));if(line.empty())continue;const auto pos=line.find('=');check(pos!=line.npos,"expected key=value in fluid.cfg");const auto key=trim(line.substr(0,pos));check(settings.emplace(key,trim(line.substr(pos+1))).second,"duplicate key: "+key);}
    check(cfg.eof(),"failed to read fluid.cfg");
    const std::set<std::string> allowed={"model","fluid","temperature_k","molar_mass_kg_mol","dt_s","duration_s","max_mach","universal_gas_constant_j_mol_k"};
    for(const auto& v:settings)check(allowed.count(v.first),"unknown option: "+v.first);
    for(const auto& key:{"model","fluid","temperature_k","molar_mass_kg_mol","dt_s","duration_s"})check(settings.count(key),"missing option: "+std::string(key));
    check(settings.at("model")=="ideal_isothermal","only the ideal_isothermal reference model is implemented");c.fluid=settings.at("fluid");check(c.fluid=="natural_gas"||c.fluid=="hydrogen"||c.fluid=="custom","unknown fluid label");
    o.temperature=number(settings.at("temperature_k"));o.molar_mass=number(settings.at("molar_mass_kg_mol"));o.dt=number(settings.at("dt_s"));o.duration=number(settings.at("duration_s"));if(settings.count("max_mach"))o.max_mach=number(settings.at("max_mach"));
    if(settings.count("universal_gas_constant_j_mol_k"))o.gas_constant=number(settings.at("universal_gas_constant_j_mol_k"));
    check(o.temperature>0&&o.molar_mass>0&&o.dt>0&&o.duration>0,"temperature, molar mass, dt and duration must be positive");
    if(c.fluid=="hydrogen")check(std::abs(o.molar_mass-.00201588)<1e-8,"hydrogen label requires molar mass 0.00201588 kg/mol");
    std::map<std::string,std::size_t> node_index,pipe_index;
    for(const auto& row:csv(dir/"nodes.csv",{"node_id","kind","initial_pressure_pa"})){
        Node n;n.id=row[0];check(!n.id.empty()&&node_index.emplace(n.id,c.network.nodes.size()).second,"empty/duplicate node ID");check(row[1]=="pressure"||row[1]=="demand","unknown node kind");n.kind=row[1]=="pressure"?Kind::Pressure:Kind::Demand;n.initial_pressure=number(row[2]);c.network.nodes.push_back(std::move(n));
    }
    for(const auto& row:csv(dir/"pipes.csv",{"pipe_id","start_node","end_node","length_m","diameter_m","friction_factor","initial_mass_flow_kg_s","reaches"})){
        Pipe p;p.id=row[0];p.start=row[1];p.end=row[2];check(!p.id.empty()&&pipe_index.emplace(p.id,c.network.pipes.size()).second,"empty/duplicate pipe ID");check(node_index.count(p.start)&&node_index.count(p.end),"unknown pipe endpoint");p.length=number(row[3]);p.diameter=number(row[4]);p.friction=number(row[5]);p.initial_mass_flow=number(row[6]);p.reaches=integer(row[7]);check(p.reaches>0,"fixed reaches must be positive");c.network.pipes.push_back(std::move(p));
    }
    for(const auto& row:csv(dir/"boundaries.csv",{"time_s","node_id","value"})){
        check(node_index.count(row[1]),"unknown boundary node");auto& series=c.network.nodes[node_index.at(row[1])].boundary;const double time=number(row[0]);check(series.times.empty()||time>series.times.back(),"duplicate/nonincreasing time for "+row[1]);series.times.push_back(time);series.values.push_back(number(row[2]));
    }
    const bool has_compressors=std::filesystem::exists(dir/"compressors.csv"),has_ratios=std::filesystem::exists(dir/"compressor_ratios.csv");
    check(has_compressors==has_ratios,"compressors.csv and compressor_ratios.csv must be supplied together");
    if(has_compressors){
        std::map<std::string,std::size_t> index;
        for(const auto& row:csv(dir/"compressors.csv",{"compressor_id","start_node","end_node","initial_mass_flow_kg_s","allow_reverse_flow"})){
            Compressor comp;comp.id=row[0];comp.start=row[1];comp.end=row[2];
            check(!comp.id.empty()&&index.emplace(comp.id,c.network.compressors.size()).second,"empty/duplicate compressor ID");
            check(node_index.count(comp.start)&&node_index.count(comp.end),"unknown compressor endpoint");
            comp.initial_mass_flow=number(row[3]);check(row[4]=="true"||row[4]=="false","allow_reverse_flow must be true or false");comp.allow_reverse_flow=row[4]=="true";
            c.network.compressors.push_back(std::move(comp));
        }
        for(const auto& row:csv(dir/"compressor_ratios.csv",{"time_s","compressor_id","pressure_ratio"})){
            check(index.count(row[1]),"unknown compressor ratio ID");auto& s=c.network.compressors[index.at(row[1])].ratio;const double t=number(row[0]);
            check(s.times.empty()||t>s.times.back(),"duplicate/nonincreasing compressor ratio time");s.times.push_back(t);s.values.push_back(number(row[2]));
        }
    }
    if(std::filesystem::exists(dir/"initial_profiles.csv")){
        std::map<std::string,std::vector<double>> profiles;
        for(const auto& row:csv(dir/"initial_profiles.csv",{"pipe_id","grid_index","pressure_pa"})){
            check(pipe_index.count(row[0]),"unknown initial-profile pipe");auto& values=profiles[row[0]];check(integer(row[1])==static_cast<int>(values.size()),"profile indices must be contiguous from zero");values.push_back(number(row[2]));
        }
        for(auto& kv:profiles){auto& p=c.network.pipes[pipe_index.at(kv.first)];check(kv.second.size()==static_cast<std::size_t>(p.reaches+1),"incomplete initial pressure profile");p.initial_pressures=std::move(kv.second);}
    }
    check(!c.network.nodes.empty()&&!c.network.pipes.empty(),"empty network");
    return c;
}
int run_case(const std::filesystem::path& dir,const std::filesystem::path& output){
    const auto input=read_case(dir);Solver solver(input.network);
    check(!std::filesystem::exists(output)||std::filesystem::is_directory(output),"output must be a directory");check(!std::filesystem::exists(output)||std::filesystem::is_empty(output),"output directory must be new or empty");std::filesystem::create_directories(output/"input");
    for(const auto& name:{"fluid.cfg","nodes.csv","pipes.csv","boundaries.csv","initial_profiles.csv","compressors.csv","compressor_ratios.csv","conversion_manifest.json","shared_initial_conditions.json"})if(std::filesystem::exists(dir/name))std::filesystem::copy_file(dir/name,output/"input"/name);
    auto status=[&](const std::string& value,const std::string& error,double elapsed){
        const auto& d=solver.diagnostics();const auto& o=input.network.options;
        std::ofstream f(output/"run.json");
        f<<std::setprecision(17)<<"{\n  \"status\": "<<json(value)
         <<",\n  \"model\": \"ideal_isothermal_prc_reference\""
         <<",\n  \"fluid\": "<<json(input.fluid)
         <<",\n  \"pressure_reference\": \"absolute\""
         <<",\n  \"field_validated\": false"
         <<",\n  \"temperature_k\": "<<o.temperature
         <<",\n  \"molar_mass_kg_mol\": "<<o.molar_mass
         <<",\n  \"universal_gas_constant_j_mol_k\": "<<o.gas_constant
         <<",\n  \"compressor_model\": \"prescribed_pressure_ratio_zero_volume_no_fuel_no_power\""
         <<",\n  \"compressors\": "<<input.network.compressors.size()
         <<",\n  \"max_compressor_pressure_residual_pa\": "<<d.max_compressor_pressure_residual
         <<",\n  \"dt_s\": "<<o.dt<<",\n  \"duration_s\": "<<o.duration
         <<",\n  \"source_case\": "<<json(std::filesystem::absolute(dir).string())
         <<",\n  \"compiler\": "<<json(__VERSION__)
         <<",\n  \"timing_includes_output_s\": "<<elapsed
         <<",\n  \"completed_steps\": "<<d.steps<<",\n  \"final_time_s\": "<<d.time
         <<",\n  \"max_cfl\": "<<d.max_cfl<<",\n  \"max_mach\": "<<d.max_mach
         <<",\n  \"max_abs_physical_mass_residual_kg\": "<<d.max_abs_physical_mass_residual
         <<",\n  \"max_abs_corrected_mass_residual_kg\": "<<d.max_abs_corrected_mass_residual
         <<",\n  \"mass_balance_note\": \"Crossed-source correction is not exact conservation of physical mass with friction\""
         <<",\n  \"residual_history_note\": \"CSV max_characteristic_residual_kg_s, max_junction_residual_kg_s, max_pressure_boundary_residual_pa and max_compressor_pressure_residual_pa are cumulative maxima through each accepted step; storage residual columns are per-step values\""
         <<",\n  \"error\": "<<json(error)<<"\n}\n";
        f.flush();check(bool(f),"failed to write run.json");
    };
    status("running","",0);const auto start=std::chrono::steady_clock::now();
    try{
        std::ofstream nodes(output/"nodes.csv"),fields_out(output/"fields.csv"),balance(output/"diagnostics.csv"),compressors_out(output/"compressors.csv");check(bool(nodes)&&bool(fields_out)&&bool(balance)&&bool(compressors_out),"cannot open output files");nodes<<std::setprecision(17);fields_out<<std::setprecision(17);balance<<std::setprecision(17);compressors_out<<std::setprecision(17);
        nodes<<"time_s,station_label,pressure_pa\n";fields_out<<"time_s,pipe_id,grid_index,x_m,pressure_pa,mass_flow_kg_s\n";
        balance<<"time_s,dt_s,max_cfl,max_mach,gas_mass_kg,boundary_mass_increment_kg,physical_mass_residual_kg,crossed_source_correction_kg,corrected_mass_residual_kg,max_characteristic_residual_kg_s,max_junction_residual_kg_s,max_pressure_boundary_residual_pa,newton_iterations,max_compressor_pressure_residual_pa\n";
        compressors_out<<"time_s,compressor_id,mass_flow_kg_s,pressure_ratio,inlet_pressure_pa,outlet_pressure_pa\n";
        solver.run([&](const Solver& s){
            const auto& d=s.diagnostics();
            for(std::size_t k=0;k<s.state().size();++k){const auto& p=s.network().pipes[k];const auto& state=s.state()[k];for(std::size_t j=0;j<state.pressure.size();++j)fields_out<<d.time<<','<<quoted(p.id)<<','<<j<<','<<j*state.dx<<','<<state.pressure[j]<<','<<state.mass_flow[j]<<'\n';}
            for(std::size_t i=0;i<s.network().nodes.size();++i)nodes<<d.time<<','<<quoted(s.network().nodes[i].id)<<','<<s.node_pressures()[i]<<'\n';
            for(const auto& comp:s.compressor_state())compressors_out<<d.time<<','<<quoted(comp.id)<<','<<comp.mass_flow<<','<<comp.ratio<<','<<comp.inlet_pressure<<','<<comp.outlet_pressure<<'\n';
            balance<<d.time<<','<<d.dt<<','<<d.max_cfl<<','<<d.max_mach<<','<<d.gas_mass<<','<<d.boundary_mass_increment<<','<<d.physical_mass_residual<<','<<d.crossed_source_correction<<','<<d.corrected_mass_residual<<','<<d.max_characteristic_residual<<','<<d.max_endpoint_residual<<','<<d.max_pressure_boundary_residual<<','<<d.last_newton_iterations<<','<<d.max_compressor_pressure_residual<<'\n';
            check(bool(nodes)&&bool(fields_out)&&bool(balance)&&bool(compressors_out),"output write failure");
        });
        nodes.flush();fields_out.flush();balance.flush();compressors_out.flush();check(bool(nodes)&&bool(fields_out)&&bool(balance)&&bool(compressors_out),"output flush failure");
        const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();status("completed","",elapsed);
        std::cout<<"Completed ideal-isothermal gas PRC reference: "<<solver.diagnostics().steps<<" steps, t="<<solver.diagnostics().time<<" s. No field-validation claim.\nOutput: "<<output.string()<<'\n';
    }catch(const std::exception& e){status("failed",e.what(),std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());throw;}
    return 0;
}
}
