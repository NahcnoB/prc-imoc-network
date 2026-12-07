#include "v50/gas_io.hpp"
#include "v50/gas_initial.hpp"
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
    const std::set<std::string> allowed={"model","fluid","temperature_k","molar_mass_kg_mol","dt_s","duration_s","max_mach","universal_gas_constant_j_mol_k",
        "eos_table","eos_identifier","eos_provider","eos_provenance","eos_composition","field_output_interval_s","node_output_interval_s",
        "include_gravity","gravity_m_s2","nonlinear_absolute_tolerance_kg_s","nonlinear_relative_tolerance","nonlinear_max_iterations","hydrogen_molar_mass_kg_mol","composition_transport"};
    for(const auto& v:settings)check(allowed.count(v.first),"unknown option: "+v.first);
    for(const auto& key:{"model","fluid","temperature_k","molar_mass_kg_mol","dt_s","duration_s"})check(settings.count(key),"missing option: "+std::string(key));
    c.model=settings.at("model");check(c.model=="ideal_isothermal"||c.model=="tabulated_isothermal"||c.model=="mixture_ideal_isothermal"||c.model=="mixture_tabulated_isothermal","unsupported gas model");c.fluid=settings.at("fluid");check(c.fluid=="natural_gas"||c.fluid=="hydrogen"||c.fluid=="custom","unknown fluid label");
    o.temperature=number(settings.at("temperature_k"));o.molar_mass=number(settings.at("molar_mass_kg_mol"));o.dt=number(settings.at("dt_s"));o.duration=number(settings.at("duration_s"));if(settings.count("max_mach"))o.max_mach=number(settings.at("max_mach"));
    if(settings.count("universal_gas_constant_j_mol_k"))o.gas_constant=number(settings.at("universal_gas_constant_j_mol_k"));
    if(settings.count("include_gravity")) {
        const auto& value=settings.at("include_gravity");
        check(value=="true"||value=="false","include_gravity must be true or false");
        o.include_gravity=value=="true";
    }
    if(settings.count("gravity_m_s2"))o.gravity=number(settings.at("gravity_m_s2"));
    if(settings.count("nonlinear_absolute_tolerance_kg_s"))o.absolute_tolerance=number(settings.at("nonlinear_absolute_tolerance_kg_s"));
    if(settings.count("nonlinear_relative_tolerance"))o.relative_tolerance=number(settings.at("nonlinear_relative_tolerance"));
    if(settings.count("nonlinear_max_iterations"))o.max_iterations=integer(settings.at("nonlinear_max_iterations"));
    check(o.absolute_tolerance>0&&o.relative_tolerance>=0&&o.max_iterations>0&&o.max_iterations<=1000,"invalid nonlinear tolerance or iteration count");
    check(o.gravity>0,"gravity_m_s2 must be positive");
    check(o.temperature>0&&o.molar_mass>0&&o.dt>0&&o.duration>0,"temperature, molar mass, dt and duration must be positive");
    if(settings.count("field_output_interval_s"))c.field_output_interval=number(settings.at("field_output_interval_s"));
    if(settings.count("node_output_interval_s"))c.node_output_interval=number(settings.at("node_output_interval_s"));
    check(c.field_output_interval>=0&&c.node_output_interval>=0,"output intervals must be nonnegative");
    const bool mixture=c.model=="mixture_ideal_isothermal"||c.model=="mixture_tabulated_isothermal";
    if(mixture)check(settings.count("hydrogen_molar_mass_kg_mol")&&settings.count("composition_transport")&&settings.at("composition_transport")=="conservative_upwind_v1","mixture model requires explicit molar mass and conservative_upwind_v1 transport");
    else check(!settings.count("hydrogen_molar_mass_kg_mol")&&!settings.count("composition_transport"),"mixture metadata requires explicit mixture model");
    double table_viscosity=0;
    const std::vector<std::string> eos_keys={"eos_table","eos_identifier","eos_provider","eos_provenance","eos_composition"};
    if(mixture){
        EosMetadata meta{"ideal binary mixture","analytic","declared linear molar mass and ideal isothermal density",o.temperature,o.molar_mass,"base gas + hydrogen mole fraction"};
        const double mh=number(settings.at("hydrogen_molar_mass_kg_mol"));
        if(c.model=="mixture_ideal_isothermal"){
            for(const auto& key:eos_keys)check(!settings.count(key),"EOS table metadata supplied for ideal mixture");
            c.network.mixture_eos=std::make_shared<const MixtureIsothermalEOS>(MixtureIsothermalEOS::ideal(meta,o.molar_mass,mh,o.gas_constant));
        }else{
            for(const auto& key:eos_keys)check(settings.count(key)&&!settings.at(key).empty(),"missing mixture EOS metadata: "+key);
            const std::filesystem::path table=settings.at("eos_table");check(table==table.filename()&&table!="."&&table!="..","mixture eos_table must be local filename");c.eos_table_file=table.string();
            meta={settings.at("eos_identifier"),settings.at("eos_provider"),settings.at("eos_provenance"),o.temperature,o.molar_mass,settings.at("eos_composition")};
            std::map<double,std::map<double,double>> data;
            for(const auto& row:csv(dir/table,{"p_pa","y","rho","chi","cT2","mu","Z"})){
                double pressure=number(row[0]),y=number(row[1]),rho=number(row[2]),mu=number(row[5]);
                check(number(row[3])>0&&number(row[4])>0&&mu>0&&number(row[6])>0,"invalid positive raw mixture table property");
                check(data[y].emplace(pressure,rho).second,"duplicate mixture p/y point");
                if(table_viscosity==0)table_viscosity=mu;else check(mu==table_viscosity,"experimental mixture transport requires explicitly constant table viscosity");
            }
            check(!data.empty(),"empty mixture table");std::vector<double> yy,pp;std::vector<std::vector<double>> rr;
            for(const auto& plane:data){yy.push_back(plane.first);std::vector<double> pgrid,rho;for(const auto& item:plane.second){pgrid.push_back(item.first);rho.push_back(item.second);}if(pp.empty())pp=pgrid;else check(pp==pgrid,"mixture table must have common rectangular pressure grid");rr.push_back(rho);}
            c.network.mixture_eos=std::make_shared<const MixtureIsothermalEOS>(MixtureIsothermalEOS::tabulated(meta,o.molar_mass,mh,yy,pp,rr));
        }
    }else if(c.model=="tabulated_isothermal"){
        for(const auto& key:eos_keys)check(settings.count(key)&&!settings.at(key).empty(),"missing EOS metadata: "+key);
        const std::filesystem::path table=settings.at("eos_table");
        check(table==table.filename()&&table!="."&&table!="..","eos_table must name a file in the case directory");
        c.eos_table_file=table.string();std::vector<double> pressure,density;
        for(const auto& row:csv(dir/table,{"pressure_pa","density_kg_m3"})){pressure.push_back(number(row[0]));density.push_back(number(row[1]));}
        EosMetadata meta{settings.at("eos_identifier"),settings.at("eos_provider"),settings.at("eos_provenance"),o.temperature,o.molar_mass,settings.at("eos_composition")};
        c.network.eos=std::make_shared<const IsothermalEOS>(IsothermalEOS::tabulated(std::move(meta),std::move(pressure),std::move(density)));
    }else{
        for(const auto& key:eos_keys)check(!settings.count(key),"EOS table metadata supplied for ideal model: "+key);
    }
    if(!mixture&&c.fluid=="hydrogen")check(std::abs(o.molar_mass-.00201588)<1e-8,"hydrogen label requires molar mass 0.00201588 kg/mol");
    std::map<std::string,std::size_t> node_index,pipe_index;
    for(const auto& row:csv(dir/"nodes.csv",{"node_id","kind","initial_pressure_pa"})){
        Node n;n.id=row[0];check(!n.id.empty()&&node_index.emplace(n.id,c.network.nodes.size()).second,"empty/duplicate node ID");check(row[1]=="pressure"||row[1]=="demand","unknown node kind");n.kind=row[1]=="pressure"?Kind::Pressure:Kind::Demand;n.initial_pressure=number(row[2]);c.network.nodes.push_back(std::move(n));
    }
    // Optional sidecar preserves the existing nodes.csv header and legacy cases.
    const bool has_elevations=std::filesystem::exists(dir/"node_elevations.csv");
    check(!o.include_gravity||has_elevations,"include_gravity requires explicit node_elevations.csv (including zero elevations)");
    if(has_elevations) {
        std::set<std::string> seen;
        for(const auto& row:csv(dir/"node_elevations.csv",{"node_id","elevation_m"})) {
            check(node_index.count(row[0])&&seen.insert(row[0]).second,"unknown/duplicate elevation node");
            c.network.nodes[node_index.at(row[0])].elevation=number(row[1]);
        }
        check(seen.size()==node_index.size(),"node_elevations.csv must include every node");
    }
    for(const auto& row:csv(dir/"pipes.csv",{"pipe_id","start_node","end_node","length_m","diameter_m","friction_factor","initial_mass_flow_kg_s","reaches"})){
        Pipe p;p.id=row[0];p.start=row[1];p.end=row[2];check(!p.id.empty()&&pipe_index.emplace(p.id,c.network.pipes.size()).second,"empty/duplicate pipe ID");check(node_index.count(p.start)&&node_index.count(p.end),"unknown pipe endpoint");p.length=number(row[3]);p.diameter=number(row[4]);p.friction=number(row[5]);p.initial_mass_flow=number(row[6]);p.reaches=integer(row[7]);check(p.reaches>0,"fixed reaches must be positive");c.network.pipes.push_back(std::move(p));
    }
    if(std::filesystem::exists(dir/"pipe_friction.csv")){
        std::set<std::string> seen;
        for(const auto& row:csv(dir/"pipe_friction.csv",{"pipe_id","model","roughness_m","dynamic_viscosity_pa_s","efficiency"})){
            check(pipe_index.count(row[0])&&seen.insert(row[0]).second,"unknown/duplicate friction pipe");
            auto& p=c.network.pipes[pipe_index.at(row[0])];
            check(row[1]=="fixed"||row[1]=="colebrook","unknown pipe friction model");
            p.friction_model=row[1]=="colebrook"?FrictionModel::Colebrook:FrictionModel::Fixed;
            p.roughness=number(row[2]);p.dynamic_viscosity=number(row[3]);p.efficiency=number(row[4]);
            check(p.roughness>=0&&p.dynamic_viscosity>0&&p.efficiency>0,"invalid roughness, viscosity or efficiency");
            if(p.friction_model==FrictionModel::Fixed)check(p.roughness==0&&p.efficiency==1,"fixed friction uses pipes.csv factor directly; roughness must be zero and efficiency one");
        }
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
    if(mixture){
        std::set<std::string> seen;
        for(const auto& row:csv(dir/"node_composition.csv",{"node_id","initial_y"})){
            check(node_index.count(row[0])&&seen.insert(row[0]).second,"unknown/duplicate composition node");c.network.nodes[node_index.at(row[0])].initial_y=number(row[1]);}
        check(seen.size()==node_index.size(),"composition sidecar requires all nodes");
        for(const auto& row:csv(dir/"initial_composition.csv",{"pipe_id","grid_index","y"})){
            check(pipe_index.count(row[0]),"unknown composition pipe");auto& p=c.network.pipes[pipe_index.at(row[0])];check(integer(row[1])==int(p.initial_y.size()),"composition grid indices must be contiguous");p.initial_y.push_back(number(row[2]));}
        for(const auto& row:csv(dir/"supply_composition.csv",{"time_s","node_id","y"})){
            check(node_index.count(row[1]),"unknown supply composition node");auto& y=c.network.nodes[node_index.at(row[1])].supply_y;double t=number(row[0]);check(y.times.empty()||t>y.times.back(),"nonincreasing supply composition times");y.times.push_back(t);y.values.push_back(number(row[2]));}
        if(table_viscosity>0)for(const auto& p:c.network.pipes)if(p.friction_model==FrictionModel::Colebrook)check(p.dynamic_viscosity==table_viscosity,"pipe fixed viscosity differs from mixture table");
    }else for(const auto& file:{"node_composition.csv","initial_composition.csv","supply_composition.csv"})check(!std::filesystem::exists(dir/file),"composition sidecar supplied for a fixed-composition case");
    check(!c.network.nodes.empty()&&!c.network.pipes.empty(),"empty network");
    return c;
}
int run_case(const std::filesystem::path& dir,const std::filesystem::path& output){
    const auto input=read_case(dir);Solver solver(input.network);
    check(!std::filesystem::exists(output)||std::filesystem::is_directory(output),"output must be a directory");check(!std::filesystem::exists(output)||std::filesystem::is_empty(output),"output directory must be new or empty");std::filesystem::create_directories(output/"input");
    for(const auto& name:{"fluid.cfg","nodes.csv","pipes.csv","boundaries.csv","initial_profiles.csv","compressors.csv","compressor_ratios.csv","conversion_manifest.json","shared_initial_conditions.json","pipe_friction.csv","node_elevations.csv","node_composition.csv","initial_composition.csv","supply_composition.csv"})if(std::filesystem::exists(dir/name))std::filesystem::copy_file(dir/name,output/"input"/name);
    if(!input.eos_table_file.empty())std::filesystem::copy_file(dir/input.eos_table_file,output/"input"/input.eos_table_file);
    write_initial_audit(audit_initial_state(solver),output/"initial_state_audit.json");
    auto status=[&](const std::string& value,const std::string& error,double elapsed){
        const auto& d=solver.diagnostics();const auto& o=input.network.options;
        std::ofstream f(output/"run.json");
        f<<std::setprecision(17)<<"{\n  \"status\": "<<json(value)
         <<",\n  \"model\": "<<json(input.network.mixture_eos?input.model+"_prc_experimental":(input.model=="ideal_isothermal"?"ideal_isothermal_prc_reference":"tabulated_isothermal_prc"))
         <<",\n  \"fluid\": "<<json(input.fluid)
         <<",\n  \"pressure_reference\": \"absolute\""
         <<",\n  \"field_validated\": false"
         <<",\n  \"temperature_k\": "<<o.temperature
         <<",\n  \"molar_mass_kg_mol\": "<<o.molar_mass
         <<",\n  \"universal_gas_constant_j_mol_k\": "<<o.gas_constant
         <<",\n  \"include_gravity\": "<<(o.include_gravity?"true":"false")
         <<",\n  \"gravity_m_s2\": "<<o.gravity
         <<",\n  \"gravity_source\": \"linear pipe elevation; old-foot/new-point trapezoid; exact new-pressure density\""
         <<",\n  \"initial_state_adjusted\": false"
         <<",\n  \"initial_state_audit\": \"initial_state_audit.json\""
         <<",\n  \"eos_identifier\": "<<json(input.network.mixture_eos?input.network.mixture_eos->metadata().identifier:input.network.eos?input.network.eos->metadata().identifier:"ideal gas")
         <<",\n  \"eos_provider\": "<<json(input.network.mixture_eos?input.network.mixture_eos->metadata().provider:input.network.eos?input.network.eos->metadata().provider:"analytic")
         <<",\n  \"eos_provenance\": "<<json(input.network.mixture_eos?input.network.mixture_eos->metadata().provenance:input.network.eos?input.network.eos->metadata().provenance:"options R T and molar mass")
         <<",\n  \"eos_composition\": "<<json(input.network.mixture_eos?input.network.mixture_eos->metadata().composition:input.network.eos?input.network.eos->metadata().composition:"fixed molar mass proxy")
         <<",\n  \"field_output_interval_s\": "<<input.field_output_interval
         <<",\n  \"node_output_interval_s\": "<<input.node_output_interval
         <<",\n  \"nonlinear_absolute_tolerance_kg_s\": "<<o.absolute_tolerance
         <<",\n  \"nonlinear_relative_tolerance\": "<<o.relative_tolerance
         <<",\n  \"nonlinear_max_iterations\": "<<o.max_iterations
         <<",\n  \"nonlinear_scaled_infinity_cutoff\": 0.05"
         <<",\n  \"nonlinear_max_backtracks\": 40"
         <<",\n  \"nonlinear_scale\": \"tau_M=atol+rtol*max(1,old pipe/compressor |M|,new demand |d|); pressure rows use old-foot admittance\""
         <<",\n  \"output_sampling\": \"accepted states at or after cadence; initial and final retained; no field interpolation; diagnostics every step\""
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
         <<",\n  \"mass_balance_note\": \"Physical mass defect is reported separately; crossed source includes friction and enabled gravity; corrected residual subtracts crossed source plus nonlinear density and variable foot terms, not a conservation fix\""
         <<",\n  \"residual_history_note\": \"CSV max_characteristic_residual_kg_s, max_junction_residual_kg_s, max_pressure_boundary_residual_pa and max_compressor_pressure_residual_pa are cumulative maxima through each accepted step; storage residual columns are per-step values\""
         <<(input.network.mixture_eos?",\n  \"experimental_composition_transport\": true,\n  \"composition_transport\": \"conservative_upwind_v1; synchronous old-flow face fluxes; outflow CFL <= 0.9\",\n  \"mixture_closure\": \"isothermal; analytic ideal binary or density-PCHIP with linear y; fixed viscosity; original PRC pressure stencil and Schur solve\",\n  \"species_balance_note\": \"Physical species residual is not forced to zero: pressure-density reset, FV/boundary quadrature difference, junction imbalance and FV residual are separately reported\"":"")
         <<",\n  \"error\": "<<json(error)<<"\n}\n";
        f.flush();check(bool(f),"failed to write run.json");
    };
    status("running","",0);const auto start=std::chrono::steady_clock::now();
    try{
        std::ofstream nodes(output/"nodes.csv"),fields_out(output/"fields.csv"),balance(output/"diagnostics.csv"),compressors_out(output/"compressors.csv");check(bool(nodes)&&bool(fields_out)&&bool(balance)&&bool(compressors_out),"cannot open output files");nodes<<std::setprecision(17);fields_out<<std::setprecision(17);balance<<std::setprecision(17);compressors_out<<std::setprecision(17);
        nodes<<"time_s,station_label,pressure_pa\n";fields_out<<"time_s,pipe_id,grid_index,x_m,pressure_pa,mass_flow_kg_s\n";
        balance<<"time_s,dt_s,max_cfl,max_mach,gas_mass_kg,boundary_mass_increment_kg,physical_mass_residual_kg,crossed_source_correction_kg,corrected_mass_residual_kg,max_characteristic_residual_kg_s,max_junction_residual_kg_s,max_pressure_boundary_residual_pa,newton_iterations,max_compressor_pressure_residual_pa,nonlinear_density_correction_kg,variable_foot_correction_kg\n";
        compressors_out<<"time_s,compressor_id,mass_flow_kg_s,pressure_ratio,inlet_pressure_pa,outlet_pressure_pa\n";
        std::ofstream composition_fields,composition_nodes,species;
        if(input.network.mixture_eos){composition_fields.open(output/"composition_fields.csv");composition_nodes.open(output/"composition_nodes.csv");species.open(output/"species_diagnostics.csv");check(bool(composition_fields)&&bool(composition_nodes)&&bool(species),"cannot create composition outputs");composition_fields<<std::setprecision(17);composition_nodes<<std::setprecision(17);species<<std::setprecision(17);
            composition_fields<<"time_s,pipe_id,grid_index,y,w,rho_kg_m3\n";composition_nodes<<"time_s,station_label,y\n";
            species<<"time_s,hydrogen_mass_kg,base_mass_kg,substeps,max_outflow_cfl,max_advective_cfl,min_cell_mass_kg,external_mass_integral_kg,external_h2_integral_kg,pipe_boundary_mass_integral_kg,pipe_boundary_h2_integral_kg,junction_mass_imbalance_integral_kg,junction_h2_imbalance_integral_kg,fv_mass_residual_kg,fv_h2_residual_kg,mass_pressure_reset_kg,h2_pressure_reset_kg,mass_quadrature_difference_kg,h2_quadrature_difference_kg,mass_identity_residual_kg,h2_identity_residual_kg,physical_h2_residual_kg,cumulative_physical_h2_residual_kg,cumulative_external_h2_integral_kg,cumulative_h2_pressure_reset_kg,cumulative_h2_quadrature_difference_kg,cumulative_junction_h2_imbalance_integral_kg,cumulative_fv_h2_residual_kg\n";
        }
        double next_fields=0,next_nodes=0;
        solver.run([&](const Solver& s){
            const auto& d=s.diagnostics();
            const double tolerance=1e-10*std::max(1.,input.network.options.duration);
            const bool last=d.time>=input.network.options.duration-tolerance;
            if(input.field_output_interval==0||d.time+tolerance>=next_fields||last){
                for(std::size_t k=0;k<s.state().size();++k){const auto& p=s.network().pipes[k];const auto& state=s.state()[k];for(std::size_t j=0;j<state.pressure.size();++j)fields_out<<d.time<<','<<quoted(p.id)<<','<<j<<','<<j*state.dx<<','<<state.pressure[j]<<','<<state.mass_flow[j]<<'\n';}
                if(input.network.mixture_eos)for(const auto& state:s.state())for(std::size_t j=0;j<state.y.size();++j)composition_fields<<d.time<<','<<quoted(state.id)<<','<<j<<','<<state.y[j]<<','<<input.network.mixture_eos->mass_fraction(state.y[j])<<','<<input.network.mixture_eos->evaluate(state.pressure[j],state.y[j]).density<<'\n';
                if(input.field_output_interval>0)next_fields=(std::floor((d.time+tolerance)/input.field_output_interval)+1)*input.field_output_interval;
            }
            if(input.node_output_interval==0||d.time+tolerance>=next_nodes||last){
                for(std::size_t i=0;i<s.network().nodes.size();++i)nodes<<d.time<<','<<quoted(s.network().nodes[i].id)<<','<<s.node_pressures()[i]<<'\n';
                for(const auto& comp:s.compressor_state())compressors_out<<d.time<<','<<quoted(comp.id)<<','<<comp.mass_flow<<','<<comp.ratio<<','<<comp.inlet_pressure<<','<<comp.outlet_pressure<<'\n';
                if(input.network.mixture_eos)for(std::size_t i=0;i<s.network().nodes.size();++i)composition_nodes<<d.time<<','<<quoted(s.network().nodes[i].id)<<','<<s.node_mole_fractions()[i]<<'\n';
                if(input.node_output_interval>0)next_nodes=(std::floor((d.time+tolerance)/input.node_output_interval)+1)*input.node_output_interval;
            }
            balance<<d.time<<','<<d.dt<<','<<d.max_cfl<<','<<d.max_mach<<','<<d.gas_mass<<','<<d.boundary_mass_increment<<','<<d.physical_mass_residual<<','<<d.crossed_source_correction<<','<<d.corrected_mass_residual<<','<<d.max_characteristic_residual<<','<<d.max_endpoint_residual<<','<<d.max_pressure_boundary_residual<<','<<d.last_newton_iterations<<','<<d.max_compressor_pressure_residual<<','<<d.nonlinear_density_correction<<','<<d.variable_foot_correction<<'\n';
            if(input.network.mixture_eos){const auto& h=s.species_diagnostics();species<<d.time<<','<<h.hydrogen_mass<<','<<h.base_mass<<','<<h.substeps<<','<<h.max_outflow_cfl<<','<<h.max_advective_cfl<<','<<h.min_cell_mass<<','<<h.external_mass_integral<<','<<h.external_h2_integral<<','<<h.pipe_boundary_mass_integral<<','<<h.pipe_boundary_h2_integral<<','<<h.junction_mass_imbalance<<','<<h.junction_h2_imbalance<<','<<h.fv_mass_residual<<','<<h.fv_h2_residual<<','<<h.mass_pressure_reset<<','<<h.h2_pressure_reset<<','<<h.mass_quadrature_difference<<','<<h.h2_quadrature_difference<<','<<h.mass_identity_residual<<','<<h.h2_identity_residual<<','<<h.physical_h2_residual<<','<<h.cumulative_physical_h2_residual<<','<<h.cumulative_external_h2_integral<<','<<h.cumulative_h2_pressure_reset<<','<<h.cumulative_h2_quadrature_difference<<','<<h.cumulative_junction_h2_imbalance<<','<<h.cumulative_fv_h2_residual<<'\n';check(bool(composition_fields)&&bool(composition_nodes)&&bool(species),"composition output write failure");}
            check(bool(nodes)&&bool(fields_out)&&bool(balance)&&bool(compressors_out),"output write failure");
        });
        nodes.flush();fields_out.flush();balance.flush();compressors_out.flush();check(bool(nodes)&&bool(fields_out)&&bool(balance)&&bool(compressors_out),"output flush failure");
        if(input.network.mixture_eos){composition_fields.flush();composition_nodes.flush();species.flush();check(bool(composition_fields)&&bool(composition_nodes)&&bool(species),"composition output flush failure");}
        const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();status("completed","",elapsed);
        std::cout<<"Completed "<<input.model<<" gas PRC: "<<solver.diagnostics().steps<<" steps, t="<<solver.diagnostics().time<<" s. No field-validation claim.\nOutput: "<<output.string()<<'\n';
    }catch(const std::exception& e){status("failed",e.what(),std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());throw;}
    return 0;
}
}
