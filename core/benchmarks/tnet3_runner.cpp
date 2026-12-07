// PRC execution harness for an EPANET-initialized PTSNet-model comparison.
// The Python orchestrator freezes the grid and valve boundary before a CFL sweep.
#include "v50/epanet.hpp"
#include "v50/prc.hpp"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
namespace fs=std::filesystem;
static void need(bool ok,const std::string& why){if(!ok)throw std::runtime_error(why);}
static std::ofstream file(const fs::path& p){std::ofstream f(p);need(bool(f),"Cannot write "+p.string());f<<std::setprecision(17);return f;}
static std::vector<std::string> fields(std::string line){std::vector<std::string> r;std::istringstream s(line);std::string t;while(std::getline(s,t,','))r.push_back(t);return r;}
struct Measure {double storage=0,flux=0,source=0,minpressure=1e300,maxpressure=-1e300,spread=0;std::map<int,double> heads;};
static Measure measure(const v50::Network& n,const std::vector<v50::PipeState>& s){
    Measure m;long double volume=0;
    auto head=[&](int node,double h){auto it=m.heads.find(node);if(it==m.heads.end())m.heads[node]=h;else m.spread=std::max(m.spread,std::abs(it->second-h));};
    for(std::size_t k=0;k<s.size();++k){const auto& v=s[k];const auto& p=n.pipes[k];
        head(p.start_node,v.h.front());head(p.end_node,v.h.back());
        for(std::size_t j=0;j<v.h.size();++j){volume+=(j==0||j+1==v.h.size()?.5L:1.L)*n.options.gravity*v.area*v.dx*v.h[j]/(v.speed*v.speed);m.minpressure=std::min(m.minpressure,v.h[j]-v.z[j]);m.maxpressure=std::max(m.maxpressure,v.h[j]-v.z[j]);}
        m.flux+=v.q_right.front()-v.q_left.back();
        auto source=[&](double q){return v.fixed_f*q*std::abs(q)/(2*p.diameter*v.area);};
        m.source+=source(v.q_left.back())-source(v.q_right.front());
    }m.storage=static_cast<double>(volume);return m;
}
int main(int argc,char** argv){
    if(argc!=8){std::cerr<<"Usage: tnet3_runner input.inp new_output toolkit_library dt duration grid.csv conductance.csv\n";return 2;}
    fs::path out=argv[2];bool created=false;
    try{
        need(!fs::exists(out)||fs::is_empty(out),"Output must be new/empty");fs::create_directories(out);created=true;
        v50::EpanetImportOptions options;options.wave_speed=1000;options.toolkit_library=argv[3];
        options.allow_hazen_williams_fixed_darcy=true;options.freeze_patterns_at_start=true;options.ptsnet_compatibility=true;
        options.ptsnet_initial_advance=true;
        auto imported=v50::read_epanet(argv[1],options);auto& n=imported.network;
        n.options.dt=std::stod(argv[4]);n.options.duration=std::stod(argv[5]);n.options.cavitation=v50::Cavitation::None;
        // Match the published mathematical single-phase case; record violations.
        // This flag is NOT a cavity model or a physical safety interpretation.
        n.options.allow_subvapor=true;
        std::map<std::string,int> pipe_ids;for(const auto& id:imported.pipe_ids)pipe_ids[id.original_id]=id.internal_id;
        std::map<int,std::size_t> index;for(std::size_t k=0;k<n.pipes.size();++k)index[n.pipes[k].id]=k;
        std::ifstream grid(argv[6]);need(bool(grid),"Missing grid input");std::string line;std::getline(grid,line);need(line=="pipe_id,reaches,wave_speed_ms","Bad grid header");std::map<int,bool> seen;
        while(std::getline(grid,line)){if(line.empty())continue;auto f=fields(line);need(f.size()==3&&pipe_ids.count(f[0]),"Bad grid row");auto& p=n.pipes[index.at(pipe_ids.at(f[0]))];need(!seen[p.id],"Duplicate grid pipe");seen[p.id]=true;p.reaches=std::stoi(f[1]);p.wave_speed=std::stod(f[2]);}
        need(seen.size()==n.pipes.size(),"Grid must specify every pipe");
        std::ifstream events(argv[7]);need(bool(events),"Missing conductance history");std::getline(events,line);need(line=="time_s,normalized_conductance","Bad conductance header");v50::TurbineSeries series;
        while(std::getline(events,line)){if(line.empty())continue;auto f=fields(line);need(f.size()==2,"Bad boundary row");series.times.push_back(std::stod(f[0]));series.values.push_back(std::stod(f[1]));}
        int valve=-1;for(const auto& id:imported.valve_ids)if(id.original_id=="VALVE-179")valve=id.internal_id;
        need(valve>0,"Case requires VALVE-179");for(auto& v:n.resistance_valves)if(v.id==valve)v.conductance=series;
        fs::copy_file(argv[1],out/"source.inp");fs::copy_file(argv[6],out/"grid.csv");fs::copy_file(argv[7],out/"conductance.csv");imported.write_metadata(out/"initial");
        v50::PrcSolver solver(n);auto nodes=file(out/"heads.csv"),diag=file(out/"diagnostics.csv"),devices=file(out/"devices.csv");
        devices<<"time_s,type,internal_id,upstream_head_m,downstream_head_m,flow_m3s,conductance,non_return_closed\n";
        nodes<<"time_s";for(const auto& id:imported.node_ids)nodes<<','<<id.original_id;nodes<<'\n';
        diag<<"time_s,dt_s,cfl,max_node_residual_m3s,max_characteristic_residual_m3s,min_pressure_head_m,max_pressure_head_m,physical_storage_m3,net_pipe_inflow_m3s,step_physical_defect_m3,step_corrected_defect_m3,junction_head_spread_m,newton_iterations\n";
        double maxphysical=0,maxcorrected=0,cumphysical=0,minpressure=1e300,maxspread=0,maxinitial=0;Measure old;bool first=true;
        auto emit=[&](){const auto& d=solver.diagnostics();const auto& pd=solver.prc_diagnostics();auto m=measure(n,solver.state());
            double defect=0,corrected=0;if(!first){defect=m.storage-old.storage-.5*d.dt*(m.flux+old.flux);corrected=defect+.25*d.dt*d.dt*(m.source-old.source);}
            maxphysical=std::max(maxphysical,std::abs(defect));maxcorrected=std::max(maxcorrected,std::abs(corrected));cumphysical+=defect;minpressure=std::min(minpressure,m.minpressure);maxspread=std::max(maxspread,m.spread);
            nodes<<d.time;for(std::size_t i=0;i<imported.node_ids.size();++i){const double h=m.heads.at(imported.node_ids[i].internal_id);nodes<<','<<h;if(first)maxinitial=std::max(maxinitial,std::abs(h-imported.node_heads_m[i]));}nodes<<'\n';
            auto write_devices=[&](const char* type,const auto& states){for(const auto& s:states)devices<<d.time<<','<<type<<','<<s.id<<','<<s.upstream_head<<','<<s.downstream_head<<','<<s.flow<<','<<s.conductance<<','<<(s.non_return_closed?1:0)<<'\n';};
            write_devices("pump",solver.pump_state());write_devices("valve",solver.resistance_valve_state());
            diag<<d.time<<','<<d.dt<<','<<d.max_cfl<<','<<d.max_junction_residual<<','<<pd.max_characteristic_residual<<','<<m.minpressure<<','<<m.maxpressure<<','<<m.storage<<','<<m.flux<<','<<defect<<','<<corrected<<','<<m.spread<<','<<pd.last_newton_iterations<<'\n';old=m;first=false;
        };
        emit();const auto begin=std::chrono::steady_clock::now();solver.run([&](double,const auto&,const auto& d){if(d.steps>0)emit();});
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        nodes.flush();diag.flush();devices.flush();need(bool(nodes)&&bool(diag)&&bool(devices),"CSV write failed");
        const auto& d=solver.diagnostics();auto summary=file(out/"summary.json");
        summary<<"{\n\"status\":\"completed\",\n\"scope\":\"single-phase PTSNet boundary model; frozen tank heads and constant-speed pumps; no field-validation claim\",\n"
        <<"\"dt_s\":"<<n.options.dt<<",\n\"duration_s\":"<<d.time<<",\n\"steps\":"<<d.steps<<",\n\"cfl\":"<<d.max_cfl
        <<",\n\"seconds_including_csv\":"<<seconds<<",\n\"node_count\":"<<n.nodes.size()<<",\n\"pipe_count\":"<<n.pipes.size()
        <<",\n\"initial_epanet_head_difference_m\":"<<maxinitial<<",\n\"max_node_residual_m3s\":"<<d.max_junction_residual
        <<",\n\"max_characteristic_residual_m3s\":"<<solver.prc_diagnostics().max_characteristic_residual
        <<",\n\"max_pump_head_residual_m\":"<<solver.prc_diagnostics().max_pump_head_residual
        <<",\n\"max_closed_pump_flow_residual_m3s\":"<<solver.prc_diagnostics().max_closed_pump_flow_residual
        <<",\n\"max_valve_head_residual_m\":"<<solver.prc_diagnostics().max_valve_head_residual
        <<",\n\"max_closed_valve_flow_residual_m3s\":"<<solver.prc_diagnostics().max_closed_valve_flow_residual
        <<",\n\"max_physical_step_defect_m3\":"<<maxphysical<<",\n\"max_corrected_step_defect_m3\":"<<maxcorrected
        <<",\n\"cumulative_physical_defect_m3\":"<<cumphysical<<",\n\"min_pressure_head_m\":"<<minpressure
        <<",\n\"subvapor_mathematical_continuation\":"<<(minpressure<n.options.vapor_head?"true":"false")
        <<",\n\"junction_head_spread_m\":"<<maxspread<<"\n}\n";
        std::cout<<out<<" completed, "<<seconds<<" s, CFL="<<d.max_cfl<<'\n';return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';if(created){auto f=file(out/"failure.txt");f<<e.what()<<'\n';}return 1;}
}
