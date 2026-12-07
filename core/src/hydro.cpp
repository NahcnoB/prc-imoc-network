#include "v50/hydro.hpp"
#include "v50/prc.hpp"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace v50 {
namespace {
void check(bool ok,const std::string& why) {if(!ok)throw std::runtime_error("Hydro case: "+why);}
std::string trim(const std::string& s) {auto a=s.find_first_not_of(" \t\r\n");return a==s.npos?"":s.substr(a,s.find_last_not_of(" \t\r\n")-a+1);}
std::vector<std::string> fields(const std::string& line) {
    std::vector<std::string> result;std::string value;bool quote=false,closed=false;
    for(std::size_t i=0;i<line.size();++i) {
        const char c=line[i];
        if(quote) {if(c=='"') {if(i+1<line.size()&&line[i+1]=='"'){value+='"';++i;}else{quote=false;closed=true;}}else value+=c;}
        else if(c==','){result.push_back(trim(value));value.clear();closed=false;}
        else if(c=='"'){check(value.empty()&&!closed,"misplaced CSV quote");quote=true;}
        else {check(!closed||c==' '||c=='\t'||c=='\r',"text after CSV quote");value+=c;}
    }
    check(!quote,"multiline or unterminated CSV field");result.push_back(trim(value));return result;
}
using Rows=std::vector<std::vector<std::string>>;
const std::vector<std::string> turbine_header={"turbine_id","epanet_equivalent_link_id","runner_diameter_m","inlet_area_m2","outlet_area_m2","inertia_kg_m2","initial_rpm","viscous_drag_nm_s"};
std::string input_bytes(const std::filesystem::path& p) {
    std::ifstream f(p,std::ios::binary);check(bool(f),"cannot read "+p.string());
    const std::string bytes((std::istreambuf_iterator<char>(f)),std::istreambuf_iterator<char>());
    check(!f.bad(),"input byte read failure: "+p.string());return bytes;
}
Rows parse_csv(const std::string& bytes,const std::filesystem::path& p,const std::vector<std::string>& header) {
    std::istringstream f(bytes);std::string line;
    check(bool(std::getline(f,line))&&fields(line)==header,"wrong CSV header in "+p.string());Rows rows;
    while(std::getline(f,line)){if(trim(line).empty())continue;auto r=fields(line);check(r.size()==header.size(),"wrong field count in "+p.string());rows.push_back(std::move(r));}
    check(f.eof(),"read failure: "+p.string());return rows;
}
Rows read(const std::filesystem::path& p,const std::vector<std::string>& header) {
    return parse_csv(input_bytes(p),p,header);
}
double number(const std::string& s) {std::size_t n=0;double v=std::stod(s,&n);check(n==s.size()&&std::isfinite(v),"expected finite number: "+s);return v;}
int integer(const std::string& s) {double v=number(s);check(v>=1&&v<=1000000&&std::floor(v)==v,"expected positive turbine ID");return static_cast<int>(v);}
std::string csv_quote(const std::string& s) {std::string r="\"";for(char c:s){if(c=='"')r+='"';r+=c;}return r+'"';}
std::string json(const std::string& s) {std::ostringstream out;out<<'"';for(unsigned char c:s){if(c=='"'||c=='\\')out<<'\\'<<char(c);else if(c<32)out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;else out<<char(c);}out<<'"';return out.str();}
TurbineMap read_map(const std::filesystem::path& p) {
    TurbineMap m;std::map<std::pair<double,double>,std::pair<double,double>> values;std::set<double> gates,speeds;
    for(const auto& r:read(p,{"gate","n11","q11","t11"})) {
        double y=number(r[0]),n=number(r[1]);gates.insert(y);speeds.insert(n);
        check(values.emplace(std::make_pair(y,n),std::make_pair(number(r[2]),number(r[3]))).second,"duplicate map grid point");
    }
    m.openings.assign(gates.begin(),gates.end());m.speed_factors.assign(speeds.begin(),speeds.end());
    for(double y:gates)for(double n:speeds) {auto i=values.find({y,n});check(i!=values.end(),"map must be a complete rectangular grid");m.discharge_factors.push_back(i->second.first);m.torque_factors.push_back(i->second.second);}
    return m;
}
std::ofstream output_file(const std::filesystem::path& p) {std::ofstream f(p);check(bool(f),"cannot write "+p.string());f<<std::setprecision(17);return f;}
struct Measures {
    long double storage=0,flux=0,source_jump=0;
    double min_pressure=1e300,max_pressure=-1e300;
};
Measures measures(const Network& net,const std::vector<PipeState>& states) {
    check(net.options.friction==Friction::Fixed&&net.options.cavitation==Cavitation::None,
          "hydro storage audit requires single-phase fixed Darcy friction");
    Measures m;
    for(std::size_t k=0;k<states.size();++k) {
        const auto& s=states[k];const auto& pipe=net.pipes[k];
        for(std::size_t j=0;j<s.h.size();++j) {
            const long double weight=j==0||j+1==s.h.size()?.5L:1.L;
            m.storage+=weight*s.h[j]*net.options.gravity*s.area*s.dx/(s.speed*s.speed);
            m.min_pressure=std::min(m.min_pressure,s.h[j]-s.z[j]);
            m.max_pressure=std::max(m.max_pressure,s.h[j]-s.z[j]);
        }
        // Summing all pipe endpoint fluxes cancels an internal turbine's two
        // equal/opposite port flows; no separate turbine volume is added.
        m.flux+=static_cast<long double>(s.q_right.front())-s.q_left.back();
        auto source=[&](double q){return s.fixed_f*q*std::abs(q)/(2*pipe.diameter*s.area);};
        m.source_jump+=static_cast<long double>(source(s.q_left.back()))-source(s.q_right.front());
    }
    check(std::isfinite(m.storage)&&std::isfinite(m.flux)&&std::isfinite(m.source_jump),"non-finite storage diagnostic");
    return m;
}
}
void attach_turbines(EpanetImportResult& imported,const std::filesystem::path& directory) {
    auto net=imported.network;check(net.turbines.empty(),"turbines already attached");
    std::set<int> turbine_ids,removed;std::map<std::string,int> links;
    for(const auto& id:imported.pipe_ids) links[id.original_id]=id.internal_id;
    const auto records=read(directory/"turbines.csv",turbine_header);
    check(!records.empty(),"no turbines supplied");
    for(const auto& r:records) {
        Turbine t;t.id=integer(r[0]);check(turbine_ids.insert(t.id).second,"duplicate turbine ID");
        check(links.count(r[1]),"unknown EPANET equivalent link: "+r[1]);const int id=links.at(r[1]);
        check(removed.insert(id).second,"equivalent link replaced twice");
        const auto p=std::find_if(net.pipes.begin(),net.pipes.end(),[&](const auto& x){return x.id==id;});
        check(p!=net.pipes.end(),"equivalent link missing");
        t.upstream_node=p->start_node;t.downstream_node=p->end_node;t.initial_flow=p->initial_flow;
        check(t.initial_flow>0,"equivalent link must be oriented in the positive generating direction");
        t.runner_diameter=number(r[2]);t.inlet_area=number(r[3]);t.outlet_area=number(r[4]);t.inertia=number(r[5]);
        t.initial_omega=number(r[6])*2*pi/60;t.viscous_drag=number(r[7]);
        t.map=read_map(directory/("map_"+std::to_string(t.id)+".csv"));
        for(const auto& row:read(directory/("control_"+std::to_string(t.id)+".csv"),{"time_s","gate","load_fraction"})) {
            const double time=number(row[0]);t.opening.times.push_back(time);t.opening.values.push_back(number(row[1]));
            t.electrical_torque.times.push_back(time);t.electrical_torque.values.push_back(number(row[2]));
        }
        validate_turbine(t,net.options.duration);
        const double head=turbine_total_head(t,p->initial_head_start,p->initial_head_end,t.initial_flow,net.options.gravity);
        const auto initial=evaluate_turbine(t,head,t.initial_omega,t.opening.at(0),net.options.density,net.options.gravity);
        check(std::abs(initial.flow-t.initial_flow)<=1e-9+1e-8*std::abs(t.initial_flow),"turbine map does not match EPANET initial flow; input is not repaired");
        check(std::abs(t.electrical_torque.at(0)-1)<=1e-12,"initial load_fraction must be 1 for steady initialization");
        const double base=initial.torque-t.viscous_drag*t.initial_omega;check(base>=0,"initial drag exceeds hydraulic torque");
        for(double& v:t.electrical_torque.values)v*=base;
        net.turbines.push_back(std::move(t));
    }
    net.pipes.erase(std::remove_if(net.pipes.begin(),net.pipes.end(),[&](const auto& p){return removed.count(p.id);}),net.pipes.end());
    for(auto& node:net.nodes) {
        node.starts.clear();node.ends.clear();
        for(const auto& p:net.pipes){if(p.start_node==node.id)node.starts.push_back(p.id);if(p.end_node==node.id)node.ends.push_back(p.id);}
    }
    if(removed.count(net.probe_pipe))net.probe_pipe=0;
    validate_network(net);
    net.warnings.push_back("Explicitly selected EPANET equivalent links are replaced by zero-volume turbine edges; original EPANET snapshot is retained, remaining initial heads/flows unchanged.");
    imported.network=std::move(net);
}
int run_hydro_case(const std::filesystem::path& input,const std::filesystem::path& directory,const std::filesystem::path& toolkit) {
    // Capture before initialization. Discover filenames from the captured CSV,
    // verify every input again after parsing, and snapshot the captured bytes.
    // Never re-copy a possibly changed source as evidence of the inputs used.
    std::map<std::string,std::string> snapshot;
    for(const auto& name:{"network.inp","transient.cfg","turbines.csv"})snapshot[name]=input_bytes(input/name);
    for(const auto& row:parse_csv(snapshot.at("turbines.csv"),input/"turbines.csv",turbine_header)) {
        const auto id=std::to_string(integer(row[0]));
        for(const auto& prefix:{"map_","control_"}) {
            const auto name=std::string(prefix)+id+".csv";
            snapshot.emplace(name,input_bytes(input/name));
        }
    }
    auto config=read_research_config(input/"transient.cfg");config.epanet.toolkit_library=toolkit;
    auto imported=read_epanet(input/"network.inp",config.epanet);apply_research_config(imported,config);
    const auto original=imported;attach_turbines(imported,input);PrcSolver solver(imported.network);
    for(const auto& item:snapshot)
        check(input_bytes(input/item.first)==item.second,"input changed during initialization: "+item.first);
    check(!std::filesystem::exists(directory)||std::filesystem::is_directory(directory),"output is not a directory");
    check(!std::filesystem::exists(directory)||std::filesystem::is_empty(directory),"output must be new or empty");
    std::filesystem::create_directories(directory/"input");
    for(const auto& item:snapshot) {
        const auto path=directory/"input"/item.first;
        std::ofstream f(path,std::ios::binary);check(bool(f),"cannot write input snapshot: "+path.string());
        f.write(item.second.data(),static_cast<std::streamsize>(item.second.size()));f.flush();
        check(bool(f),"input snapshot write failure: "+path.string());f.close();
        check(bool(f)&&input_bytes(path)==item.second,"input snapshot byte verification failed: "+path.string());
    }
    original.write_metadata(directory);
    std::map<int,std::string> names;for(const auto& id:imported.pipe_ids)names[id.internal_id]=id.original_id;
    const auto start=std::chrono::steady_clock::now();double max_energy=0,max_head_change=0;
    Measures previous;bool first_measurement=true;
    long double initial_storage=0,integral_flux=0,cumulative_corrected=0;
    long double max_physical=0,max_corrected=0,max_cumulative_physical=0,max_cumulative_corrected=0;
    auto status=[&](const std::string& state,const std::string& error) {
        auto f=output_file(directory/"run.json");const auto& d=solver.diagnostics();const auto& prc=solver.prc_diagnostics();
        f<<"{\n  \"status\": "<<json(state)<<",\n  \"model\": \"PRC water network with generating-quadrant turbine maps and trapezoidal rotor\",\n  \"field_validated\": false,\n  \"initial_state\": \"EPANET t=0 H/Q preserved in remaining pipes; explicitly selected equivalent links replaced with turbine edges\",\n  \"rotor_work_quadrature\": \"dt times average omega times average torque; not trapezoidal endpoint power\",\n  \"steps\": "<<d.steps<<",\n  \"final_time_s\": "<<d.time<<",\n  \"max_cfl\": "<<d.max_cfl<<",\n  \"max_junction_residual_m3s\": "<<d.max_junction_residual<<",\n  \"max_turbine_flow_residual_m3s\": "<<prc.max_turbine_flow_residual<<",\n  \"max_turbine_rotor_torque_residual_nm\": "<<prc.max_turbine_rotor_torque_residual<<",\n  \"max_turbine_rotor_energy_residual_j\": "<<prc.max_turbine_rotor_energy_residual<<",\n  \"input_snapshot_files\": "<<snapshot.size()<<",\n  \"input_snapshot_consistency\": \"Bytes captured before parsing, verified after initialization, and snapshot-written from captured bytes\",\n  \"max_abs_rotor_energy_residual_j\": "<<max_energy<<",\n  \"max_step_physical_storage_defect_m3\": "<<max_physical<<",\n  \"max_step_prc_corrected_storage_defect_m3\": "<<max_corrected<<",\n  \"max_cumulative_physical_storage_defect_m3\": "<<max_cumulative_physical<<",\n  \"max_cumulative_prc_corrected_storage_defect_m3\": "<<max_cumulative_corrected<<",\n  \"storage_audit\": \"Physical head-weighted pipe storage minus trapezoidal endpoint flux; PRC-corrected residual separately adds dt^2/4 times the endpoint Darcy-source jump change. Internal turbine port flows cancel. A small corrected residual is not exact physical mass conservation.\",\n  \"max_head_change_m\": "<<max_head_change<<",\n  \"wall_seconds_including_output\": "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<",\n  \"compiler\": "<<json(__VERSION__)<<",\n  \"error\": "<<json(error)<<"\n}\n";
        f.flush();check(bool(f),"run.json write failed");
    };
    status("running","");
    try {
        auto fields_out=output_file(directory/"fields.csv"),machines=output_file(directory/"turbines.csv");
        auto diagnostics=output_file(directory/"diagnostics.csv");
        fields_out<<"time_s,pipe_id,grid_index,x_m,head_m,flow_m3s\n";
        machines<<"time_s,turbine_id,upstream_head_m,downstream_head_m,total_head_m,flow_m3s,omega_rad_s,rpm,gate,hydraulic_torque_nm,electrical_torque_nm,drag_torque_nm,hydraulic_power_w,shaft_power_w,electrical_power_w,drag_power_w,kinetic_energy_j,step_shaft_work_j,step_electrical_work_j,step_drag_work_j,step_kinetic_energy_change_j,rotor_energy_residual_j\n";
        diagnostics<<"time_s,dt_s,steps,max_cfl,max_junction_residual_m3s,min_pressure_head_m,max_pressure_head_m,physical_storage_m3,endpoint_net_inflow_m3s,endpoint_source_jump_m3s2,step_physical_balance_defect_m3,step_prc_source_correction_m3,step_prc_corrected_defect_m3,cumulative_physical_defect_m3,cumulative_prc_corrected_defect_m3,max_turbine_flow_residual_m3s,max_turbine_rotor_torque_residual_nm,max_turbine_rotor_energy_residual_j\n";
        solver.run([&](double time,const auto& states,const auto& d) {
            const auto m=measures(imported.network,states);long double physical=0,correction=0,corrected=0;
            if(first_measurement) {initial_storage=m.storage;first_measurement=false;}
            else {
                const long double flux=.5L*d.dt*(previous.flux+m.flux);integral_flux+=flux;
                physical=m.storage-previous.storage-flux;
                correction=.25L*d.dt*d.dt*(m.source_jump-previous.source_jump);
                corrected=physical+correction;cumulative_corrected+=corrected;
                max_physical=std::max(max_physical,std::abs(physical));max_corrected=std::max(max_corrected,std::abs(corrected));
            }
            const auto cumulative_physical=m.storage-initial_storage-integral_flux;
            max_cumulative_physical=std::max(max_cumulative_physical,std::abs(cumulative_physical));
            max_cumulative_corrected=std::max(max_cumulative_corrected,std::abs(cumulative_corrected));
            const auto& prc=solver.prc_diagnostics();
            diagnostics<<time<<','<<d.dt<<','<<d.steps<<','<<d.max_cfl<<','<<d.max_junction_residual<<','<<m.min_pressure<<','<<m.max_pressure<<','<<m.storage<<','<<m.flux<<','<<m.source_jump<<','<<physical<<','<<correction<<','<<corrected<<','<<cumulative_physical<<','<<cumulative_corrected<<','<<prc.max_turbine_flow_residual<<','<<prc.max_turbine_rotor_torque_residual<<','<<prc.max_turbine_rotor_energy_residual<<'\n';
            previous=m;
            for(std::size_t k=0;k<states.size();++k)for(std::size_t j=0;j<states[k].h.size();++j) {
                const auto& s=states[k];const auto& p=imported.network.pipes[k];const double initial=p.initial_head_start+(p.initial_head_end-p.initial_head_start)*double(j)/(s.h.size()-1);
                max_head_change=std::max(max_head_change,std::abs(s.h[j]-initial));
                if(d.steps%config.options.output_every==0||time>=config.options.duration)fields_out<<time<<','<<csv_quote(names.at(p.id))<<','<<j<<','<<j*s.dx<<','<<s.h[j]<<','<<s.q_right[j]<<'\n';
            }
            for(const auto& t:solver.turbine_state()) {
                max_energy=std::max(max_energy,std::abs(t.rotor_energy_residual));
                machines<<time<<','<<t.id<<','<<t.upstream_head<<','<<t.downstream_head<<','<<t.total_head<<','<<t.flow<<','<<t.omega<<','<<t.omega*60/(2*pi)<<','<<t.gate<<','<<t.hydraulic_torque<<','<<t.electrical_torque<<','<<t.drag_torque<<','<<t.hydraulic_power<<','<<t.shaft_power<<','<<t.electrical_power<<','<<t.drag_power<<','<<t.kinetic_energy<<','<<t.step_shaft_work<<','<<t.step_electrical_work<<','<<t.step_drag_work<<','<<t.step_kinetic_energy_change<<','<<t.rotor_energy_residual<<'\n';
            }
            check(bool(fields_out)&&bool(machines)&&bool(diagnostics),"result write failed");
        });
        fields_out.flush();machines.flush();diagnostics.flush();
        check(bool(fields_out)&&bool(machines)&&bool(diagnostics),"result flush failed");status("completed","");
    } catch(const std::exception& e) {status("failed",e.what());throw;}
    std::cout<<"Completed EPANET-initialized PRC/turbine reference: "<<solver.diagnostics().steps<<" steps. No field-validation claim.\nOutput: "<<directory.string()<<'\n';return 0;
}
}
