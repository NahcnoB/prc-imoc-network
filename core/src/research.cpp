#include "v50/research.hpp"
#include "v50/prc.hpp"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace v50 {
namespace {
void require(bool ok,const std::string& why) {if(!ok) throw std::runtime_error(why);}
std::string trim(std::string s) {
    const auto a=s.find_first_not_of(" \t\r\n");
    return a==std::string::npos?"":s.substr(a,s.find_last_not_of(" \t\r\n")-a+1);
}
double number(const std::string& s) {
    std::size_t end=0;double v=std::stod(s,&end);
    require(end==s.size()&&std::isfinite(v),"Expected a finite number: "+s);return v;
}
int positive_integer(const std::string& s) {
    const double v=number(s);require(v>=1&&v<=10000000&&std::floor(v)==v,"Expected a positive integer: "+s);return static_cast<int>(v);
}
bool boolean(const std::string& s) {
    require(s=="true"||s=="false","Expected true or false: "+s);return s=="true";
}
std::string csv(const std::string& s) {
    std::string r="\"";for(char c:s) {if(c=='\"')r+='\"';r+=c;}return r+'\"';
}
std::string json(const std::string& s) {
    std::ostringstream r;r<<'\"';for(unsigned char c:s) {
        if(c=='\"'||c=='\\')r<<'\\'<<char(c);
        else if(c<32)r<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;
        else r<<char(c);
    }r<<'\"';return r.str();
}
std::ofstream output_file(const std::filesystem::path& p) {
    std::ofstream f(p);require(bool(f),"Cannot write "+p.string());f<<std::setprecision(17);return f;
}
struct Measures {double storage=0,flux=0,source_jump=0,min_pressure=1e300,max_pressure=-1e300;};
Measures measures(const Network& n,const std::vector<PipeState>& states) {
    Measures m;long double volume=0;
    for(std::size_t k=0;k<states.size();++k) {
        const auto& s=states[k];const auto& p=n.pipes[k];
        for(std::size_t j=0;j<s.h.size();++j) {
            volume+=(j==0||j+1==s.h.size()?.5L:1.L)*s.h[j]*n.options.gravity*s.area*s.dx/(s.speed*s.speed);
            m.min_pressure=std::min(m.min_pressure,s.h[j]-s.z[j]);
            m.max_pressure=std::max(m.max_pressure,s.h[j]-s.z[j]);
        }
        m.flux+=s.q_right.front()-s.q_left.back();
        auto source=[&](double q){return s.fixed_f*q*std::abs(q)/(2*p.diameter*s.area);};
        m.source_jump+=source(s.q_left.back())-source(s.q_right.front());
    }
    m.storage=static_cast<double>(volume);return m;
}
}

ResearchConfig read_research_config(const std::filesystem::path& path) {
    ResearchConfig c;c.options.cavitation=Cavitation::None;c.options.friction=Friction::Fixed;
    std::ifstream in(path);require(bool(in),"Cannot read transient configuration: "+path.string());
    std::string line;std::set<std::string> seen;int lineno=0;
    while(std::getline(in,line)) {
        ++lineno;const auto comment=line.find('#');if(comment!=std::string::npos)line.erase(comment);
        line=trim(line);if(line.empty())continue;
        try {
            const auto eq=line.find('=');require(eq!=std::string::npos,"Expected key=value");
            const auto key=trim(line.substr(0,eq)),value=trim(line.substr(eq+1));
            require(seen.insert(key).second,"Duplicate key: "+key);
            if(key=="dt")c.options.dt=number(value);
            else if(key=="duration")c.options.duration=number(value);
            else if(key=="reaches")c.options.reaches=positive_integer(value);
            else if(key=="wave_speed")c.epanet.wave_speed=number(value);
            else if(key=="output_every")c.options.output_every=positive_integer(value);
            else if(key=="allow_hazen_williams_fixed_darcy")c.epanet.allow_hazen_williams_fixed_darcy=boolean(value);
            else if(key=="freeze_patterns_at_start")c.epanet.freeze_patterns_at_start=boolean(value);
            else if(key=="allow_subvapor")c.allow_subvapor=boolean(value);
            else if(key=="vapor_head")c.options.vapor_head=number(value);
            else if(key=="friction")require(value=="epanet_fixed","This baseline requires friction=epanet_fixed; changing the source law needs a separate equilibrium check");
            else if(key=="cavitation")require(value=="none","This EPANET PRC milestone supports cavitation=none only");
            else if(key.rfind("pipe_reaches.",0)==0)c.pipe_reaches.emplace(key.substr(13),positive_integer(value));
            else if(key.rfind("pipe_wave_speed.",0)==0)c.pipe_wave_speeds.emplace(key.substr(16),number(value));
            else if(key.rfind("reservoir_port_elevation.",0)==0)c.reservoir_port_elevations.emplace(key.substr(25),number(value));
            else if(key.rfind("demand_ramp.",0)==0) {
                auto values=value;std::replace(values.begin(),values.end(),',',' ');std::istringstream s(values);
                DemandRamp r;r.enabled=true;std::string extra;
                require(bool(s>>r.start>>r.duration>>r.multiplier)&&!(s>>extra),"Demand ramp requires start_s, duration_s, final_multiplier");
                c.demand_ramps.emplace(key.substr(12),r);
            } else throw std::runtime_error("Unknown transient key: "+key);
        } catch(const std::exception& e) {throw std::runtime_error(path.string()+":"+std::to_string(lineno)+": "+e.what());}
    }
    require(!in.bad(),"Transient configuration read failed");
    for(const auto* key:{"dt","duration","reaches","wave_speed"})require(seen.count(key),std::string("Missing required transient key: ")+key);
    require(c.options.dt>0&&c.options.duration>=0&&c.epanet.wave_speed>0,"dt and wave_speed must be positive; duration must be nonnegative");
    return c;
}

void apply_research_config(EpanetImportResult& imported,const ResearchConfig& c) {
    auto& n=imported.network;
    // Retain EPANET fluid properties; the sidecar supplies transient controls.
    n.options.dt=c.options.dt;n.options.duration=c.options.duration;
    n.options.reaches=c.options.reaches;n.options.output_every=c.options.output_every;
    n.options.friction=Friction::Fixed;n.options.cavitation=Cavitation::None;
    n.options.vapor_head=c.options.vapor_head;n.options.allow_subvapor=c.allow_subvapor;
    std::map<std::string,int> pipes,nodes;
    for(const auto& id:imported.pipe_ids)pipes[id.original_id]=id.internal_id;
    for(const auto& id:imported.node_ids)nodes[id.original_id]=id.internal_id;
    for(auto& p:n.pipes) {p.reaches=c.options.reaches;p.wave_speed=c.epanet.wave_speed;}
    auto pipe=[&](const std::string& id)->Pipe& {
        require(pipes.count(id),"Unknown EPANET pipe ID in transient configuration: "+id);
        const auto it=std::find_if(n.pipes.begin(),n.pipes.end(),[&](const auto& p){return p.id==pipes.at(id);});
        require(it!=n.pipes.end(),"EPANET link is not a transient pipe: "+id);return *it;
    };
    for(const auto& p:c.pipe_reaches)pipe(p.first).reaches=p.second;
    for(const auto& p:c.pipe_wave_speeds) {require(p.second>0,"Pipe wave speed must be positive");pipe(p.first).wave_speed=p.second;}
    for(const auto& p:c.reservoir_port_elevations) {
        require(nodes.count(p.first),"Unknown EPANET reservoir ID: "+p.first);
        auto it=std::find_if(n.nodes.begin(),n.nodes.end(),[&](const auto& node){return node.id==nodes.at(p.first);});
        require(it!=n.nodes.end()&&it->kind==NodeKind::Reservoir,"Port elevation must name a reservoir: "+p.first);
        it->elevation=p.second;
    }
    for(const auto& id:imported.node_ids) {
        const auto it=std::find_if(n.nodes.begin(),n.nodes.end(),[&](const auto& node){return node.id==id.internal_id;});
        if(it!=n.nodes.end()&&it->kind==NodeKind::Reservoir)
            require(c.reservoir_port_elevations.count(id.original_id),"Missing reservoir_port_elevation."+id.original_id+" (EPANET reservoir elevation is its water surface, not pipe-port elevation)");
    }
    for(const auto& r:c.demand_ramps) {
        require(nodes.count(r.first),"Unknown EPANET node ID in demand ramp: "+r.first);
        auto it=std::find_if(n.nodes.begin(),n.nodes.end(),[&](const auto& node){return node.id==nodes.at(r.first);});
        require(it!=n.nodes.end(),"Missing imported node: "+r.first);it->demand_ramp=r.second;
    }
    validate_network(n);
    n.warnings.erase(std::remove_if(n.warnings.begin(),n.warnings.end(),[](const std::string& warning){return warning.rfind("Reservoir INP elevation is hydraulic head",0)==0;}),n.warnings.end());
}

int run_epanet_case(const std::filesystem::path& inp,const std::filesystem::path& config,
                   const std::filesystem::path& directory,const std::string& method,
                   const std::filesystem::path& toolkit) {
    require(method=="prc"||method=="explicit","Method must be prc or explicit");
    auto c=read_research_config(config);c.epanet.toolkit_library=toolkit;
    auto imported=read_epanet(inp,c.epanet);apply_research_config(imported,c);
    require(!std::filesystem::exists(directory)||std::filesystem::is_empty(directory),"Research output directory must be new or empty: "+directory.string());
    std::filesystem::create_directories(directory);
    std::filesystem::copy_file(inp,directory/"source.inp");
    std::filesystem::copy_file(config,directory/"transient.cfg");
    imported.write_metadata(directory);
    auto field=output_file(directory/"transient.csv"),diagnostics=output_file(directory/"research_diagnostics.csv");
    auto grid=output_file(directory/"grid.csv");
    field<<"time_s,pipe_id,grid_index,x_m,head_m,pressure_head_m,q_left_m3s,q_right_m3s\n";
    diagnostics<<"time_s,dt_s,steps,max_cfl,max_junction_residual_m3s,min_pressure_head_m,max_pressure_head_m,physical_storage_m3,boundary_net_inflow_m3s,step_physical_balance_defect_m3,step_prc_corrected_defect_m3,cumulative_physical_defect_m3\n";
    grid<<"pipe_id,length_m,wave_speed_ms,reaches,dx_m,requested_dt_s,requested_cfl\n";
    std::unordered_map<int,std::string> ids;for(const auto& id:imported.pipe_ids)ids[id.internal_id]=id.original_id;
    Measures old;double initial_volume=0,integral_flux=0,max_drift=0,min_pressure=1e300,max_corrected=0;
    bool first=true;double elapsed=0;Diagnostics final;std::string status="failed",error;
    auto summary=[&] {
        auto f=output_file(directory/"run.json");
        f<<"{\n  \"status\": "<<json(status)<<",\n  \"method\": "<<json(method)
         <<",\n  \"equations\": \"single-phase constant-wave-speed waterhammer\",\n  \"initial_state\": \"EPANET hydraulic result at t=0; not re-solved by transient code\",\n"
         <<"  \"friction\": \"fixed Darcy coefficient matched to EPANET initial pipe loss\",\n"
         <<"  \"gravity_ms2\": "<<imported.network.options.gravity<<",\n  \"density_kgm3\": "<<imported.network.options.density
         <<",\n  \"kinematic_viscosity_m2s\": "<<imported.network.options.viscosity<<",\n"
         <<"  \"compiler\": "<<json(__VERSION__)<<",\n  \"steps\": "<<final.steps<<",\n  \"final_time_s\": "<<final.time
         <<",\n  \"wall_seconds_including_output\": "<<elapsed<<",\n  \"max_junction_residual_m3s\": "<<final.max_junction_residual
         <<",\n  \"max_head_change_from_initial_m\": "<<max_drift<<",\n  \"min_pressure_head_m\": "<<min_pressure
         <<",\n  \"max_prc_corrected_storage_defect_m3\": ";
        if(method=="prc")f<<max_corrected;else f<<"null";
        f<<",\n  \"allow_subvapor\": "<<(c.allow_subvapor?"true":"false")<<",\n  \"error\": "<<json(error)<<"\n}\n";
        f.flush();require(bool(f),"Research run.json write failed");
    };
    const auto started=std::chrono::steady_clock::now();
    try {
        auto observe=[&](double t,const std::vector<PipeState>& states,const Diagnostics& d) {
            final=d;const auto m=measures(imported.network,states);min_pressure=std::min(min_pressure,m.min_pressure);
            double defect=0,corrected=0;
            if(first) {
                initial_volume=m.storage;
                for(std::size_t k=0;k<states.size();++k) {
                    const auto& p=imported.network.pipes[k];const auto& s=states[k];
                    grid<<csv(ids.at(p.id))<<','<<p.length<<','<<s.speed<<','<<s.h.size()-1<<','<<s.dx<<','<<c.options.dt<<','<<s.speed*c.options.dt/s.dx<<'\n';
                }
                first=false;
            } else {
                const double flux=.5*d.dt*(old.flux+m.flux);integral_flux+=flux;
                defect=m.storage-old.storage-flux;
                corrected=defect+.25*d.dt*d.dt*(m.source_jump-old.source_jump);
                if(method=="prc")max_corrected=std::max(max_corrected,std::abs(corrected));
            }
            diagnostics<<t<<','<<d.dt<<','<<d.steps<<','<<d.max_cfl<<','<<d.max_junction_residual<<','<<m.min_pressure<<','<<m.max_pressure<<','<<m.storage<<','<<m.flux<<','<<defect<<',';
            if(method=="prc")diagnostics<<corrected;
            diagnostics<<','<<m.storage-initial_volume-integral_flux<<'\n';
            for(std::size_t k=0;k<states.size();++k) {
                const auto& p=imported.network.pipes[k];const auto& s=states[k];
                for(std::size_t j=0;j<s.h.size();++j) {
                    const double fraction=double(j)/(s.h.size()-1),h0=p.initial_head_start+(p.initial_head_end-p.initial_head_start)*fraction;
                    max_drift=std::max(max_drift,std::abs(s.h[j]-h0));
                    if(d.steps%c.options.output_every==0||t>=c.options.duration-1e-12)
                        field<<t<<','<<csv(ids.at(p.id))<<','<<j<<','<<j*s.dx<<','<<s.h[j]<<','<<s.h[j]-s.z[j]<<','<<s.q_left[j]<<','<<s.q_right[j]<<'\n';
                }
            }
            old=m;
            require(c.allow_subvapor||m.min_pressure>=c.options.vapor_head-1e-8,"Single-phase calculation crossed vapor pressure; enable a validated cavity model before interpreting this as physical water flow (allow_subvapor=true is for mathematical tests only)");
            require(bool(field)&&bool(diagnostics)&&bool(grid),"Research output write failed");
        };
        if(method=="prc") {PrcSolver solver(imported.network);solver.run(observe);}
        else {Solver solver(imported.network);solver.run(observe);}
        field.flush();diagnostics.flush();grid.flush();
        require(bool(field)&&bool(diagnostics)&&bool(grid),"Research output flush failed");
        status="completed";
    } catch(const std::exception& e) {
        error=e.what();elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();summary();throw;
    }
    elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();summary();
    for(const auto& warning:imported.network.warnings)std::cerr<<"warning: "<<warning<<'\n';
    std::cout<<"Completed EPANET -> "<<method<<": "<<final.steps<<" steps, t="<<final.time<<" s, max CFL="<<final.max_cfl
             <<", junction residual="<<final.max_junction_residual<<" m3/s\nEPANET initial-state maximum head change: "<<max_drift
             <<" m (includes intentional events)\nWall time including output: "<<elapsed<<" s\nOutput: "<<directory.string()<<'\n';
    return 0;
}
}
