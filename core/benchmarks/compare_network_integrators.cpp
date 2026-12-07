// Equal-work, no-file-I/O timing harness for PRC and Gauss-Legendre network steps.
// The Python driver freezes the physical model and records hashes before runs.
#include "v50/epanet.hpp"
#include "v50/prc.hpp"
#include "v50/gl2.hpp"
#include "v50/moc_network.hpp"
#include "v50/compact.hpp"
#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <vector>
namespace fs = std::filesystem;
using Clock=std::chrono::steady_clock;
class MidpointSolver:public v50::Gl2Solver { public: explicit MidpointSolver(v50::Network n):v50::Gl2Solver(std::move(n),v50::Gl2Method::ImplicitMidpoint){} };
class CompactCnSolver:public v50::CompactSolver { public: explicit CompactCnSolver(v50::Network n):v50::CompactSolver(std::move(n),v50::CompactMethod::Trapezoidal,v50::CompactStageSolve::Condensed){} };
class CompactGl2FullSolver:public v50::CompactSolver { public: explicit CompactGl2FullSolver(v50::Network n):v50::CompactSolver(std::move(n),v50::CompactMethod::GaussLegendre4,v50::CompactStageSolve::Full){} };
class CompactCnFullSolver:public v50::CompactSolver { public: explicit CompactCnFullSolver(v50::Network n):v50::CompactSolver(std::move(n),v50::CompactMethod::Trapezoidal,v50::CompactStageSolve::Full){} };
static double seconds(Clock::time_point a,Clock::time_point b){return std::chrono::duration<double>(b-a).count();}
static void need(bool ok,const std::string& why){if(!ok)throw std::runtime_error(why);}
static std::ofstream file(const fs::path& p){std::ofstream f(p);need(bool(f),"Cannot write "+p.string());f<<std::setprecision(17);return f;}
static std::vector<std::string> fields(std::string line){std::vector<std::string> r;std::istringstream s(line);std::string t;while(std::getline(s,t,','))r.push_back(t);return r;}
static const std::array<std::string,5> monitor_names{{"JUNCTION-30","JUNCTION-16","JUNCTION-20","JUNCTION-45","JUNCTION-90"}};
struct Probe {std::size_t pipe,index;};
struct Sample {double t;std::array<double,5> h;};
struct InitialPoint {std::size_t pipe,index;double supplied_h,supplied_q,h,q_left,q_right;};
struct InitialNode {int id;double supplied_h,h;};
struct InitialDevice {std::string kind;int id;double supplied_q,q;};
struct Result {
    std::vector<Sample> native,common;
    std::vector<InitialPoint> initial,final_state;
    std::vector<InitialNode> initial_nodes;
    std::vector<InitialDevice> initial_devices;
    double setup_seconds=0,integration_seconds=0,min_pressure=1e300,max_pressure=-1e300;
    double max_cfl=0,max_node_residual=0;
    double max_stage_residual=0,max_endpoint_residual=0,cumulative_storage_residual=0,max_characteristic_residual=0;
    double max_initial_head_change=0,max_initial_flow_change=0,max_head_deviation=0;
    double initial_projection_seconds=0,initial_projection_scaled_residual=0,max_hidden_scaled_residual=0;
    double compact_stage_seconds=0,compact_endpoint_seconds=0;
    std::size_t compact_stage_factorizations=0,compact_endpoint_factorizations=0;
    std::size_t stage_unknowns=0,global_stage_unknowns=0,max_pipe_stage_unknowns=0;
    std::size_t local_factorizations=0,global_factorizations=0,stage_regularity_factorizations=0;
    double stage_partition_seconds=0,local_elimination_seconds=0,global_linear_seconds=0,local_recovery_seconds=0;
    std::size_t steps=0;
};
static std::array<Probe,5> probes(const v50::EpanetImportResult& source) {
    std::array<Probe,5> p{};
    for(std::size_t i=0;i<p.size();++i){
        int id=-1;for(const auto& n:source.node_ids)if(n.original_id==monitor_names[i])id=n.internal_id;
        need(id>=0,"Missing monitor "+monitor_names[i]);bool found=false;
        for(std::size_t j=0;j<source.network.pipes.size()&&!found;++j){const auto& pipe=source.network.pipes[j];
            if(pipe.start_node==id){p[i]={j,0};found=true;}
            else if(pipe.end_node==id){p[i]={j,static_cast<std::size_t>(pipe.reaches)};found=true;}
        }need(found,"Monitor has no pipe: "+monitor_names[i]);
    }return p;
}
template<class Solver> static Result solve(const v50::Network& n,const std::array<Probe,5>& p,double sample_dt) {
    Result result;const auto setup_begin=Clock::now();Solver solver(n);const auto setup_end=Clock::now();
    result.setup_seconds=seconds(setup_begin,setup_end);
    if constexpr(std::is_base_of_v<v50::CompactSolver,Solver>){
        result.initial_projection_seconds=solver.compact_diagnostics().initial_projection_seconds;
        result.initial_projection_scaled_residual=solver.compact_diagnostics().initial_projection_scaled_residual;
    }
    // Preserve the constructor's full initial state and its change from the
    // supplied EPANET snapshot. Capture is outside both timed regions for all
    // algorithms; any consistency projection itself is inside constructor time.
    for(std::size_t k=0;k<n.pipes.size();++k){
        const auto& pipe=n.pipes[k];const auto& s=solver.state()[k];
        for(std::size_t j=0;j<s.h.size();++j){
            const double h0=pipe.initial_head_start+double(j)/pipe.reaches*(pipe.initial_head_end-pipe.initial_head_start);
            result.initial.push_back({k,j,h0,pipe.initial_flow,s.h[j],s.q_left[j],s.q_right[j]});
            result.max_initial_head_change=std::max(result.max_initial_head_change,std::abs(s.h[j]-h0));
            result.max_initial_flow_change=std::max({result.max_initial_flow_change,std::abs(s.q_left[j]-pipe.initial_flow),std::abs(s.q_right[j]-pipe.initial_flow)});
        }
    }
    std::map<int,double> initial_heads;
    for(std::size_t k=0;k<n.pipes.size();++k){initial_heads[n.pipes[k].start_node]=solver.state()[k].h.front();initial_heads[n.pipes[k].end_node]=solver.state()[k].h.back();}
    auto initial_device=[&](const auto& devices,const auto& states,const std::string& kind){
        for(const auto& s:states){const auto it=std::find_if(devices.begin(),devices.end(),[&](const auto& d){return d.id==s.id;});
            need(it!=devices.end(),"Initial device id mismatch");result.initial_devices.push_back({kind,s.id,it->initial_flow,s.flow});
            initial_heads[it->upstream_node]=s.upstream_head;initial_heads[it->downstream_node]=s.downstream_head;
            result.max_initial_flow_change=std::max(result.max_initial_flow_change,std::abs(s.flow-it->initial_flow));}
    };
    initial_device(n.constant_speed_pumps,solver.pump_state(),"pump");initial_device(n.resistance_valves,solver.resistance_valve_state(),"resistance_valve");
    for(const auto& node:n.nodes){
        const double supplied=node.kind==v50::NodeKind::Reservoir?node.reservoir_head:node.initial_head;
        need(initial_heads.count(node.id)>0,"Initial node has no pipe/device head");
        const double h=initial_heads.at(node.id);result.initial_nodes.push_back({node.id,supplied,h});
        result.max_initial_head_change=std::max(result.max_initial_head_change,std::abs(h-supplied));
    }
    const double dt=n.options.dt;const auto stride=static_cast<std::size_t>(std::llround(sample_dt/dt));
    need(stride>0&&std::abs(stride*dt-sample_dt)<=1e-10*sample_dt,"Common sampling period must be integer multiple of step");
    const auto steps=static_cast<std::size_t>(std::ceil(n.options.duration/dt-1e-12));
    result.native.reserve(steps+1);result.common.reserve(steps/stride+2);
    auto record=[&](double time,bool common){
        const auto& states=solver.state();Sample s;s.t=time;
        for(std::size_t i=0;i<p.size();++i)s.h[i]=states[p[i].pipe].h[p[i].index];
        result.native.push_back(s);if(common)result.common.push_back(s);
        for(std::size_t k=0;k<states.size();++k)for(std::size_t j=0;j<states[k].h.size();++j){
            const auto& state=states[k];const auto& pipe=n.pipes[k];
            const double initial_h=pipe.initial_head_start+double(j)/pipe.reaches*(pipe.initial_head_end-pipe.initial_head_start);
            result.max_head_deviation=std::max(result.max_head_deviation,std::abs(state.h[j]-initial_h));
            result.min_pressure=std::min(result.min_pressure,state.h[j]-state.z[j]);
            result.max_pressure=std::max(result.max_pressure,state.h[j]-state.z[j]);
        }
    };
    record(0,true);const auto begin=Clock::now();
    for(std::size_t k=1;k<=steps;++k){
        const double target=k==steps?n.options.duration:std::min(n.options.duration,k*dt);
        solver.step(target-solver.diagnostics().time);
        record(target,k%stride==0||k==steps);
        result.max_cfl=std::max(result.max_cfl,solver.diagnostics().max_cfl);
        result.max_node_residual=std::max(result.max_node_residual,solver.diagnostics().max_junction_residual);
        if constexpr(std::is_base_of_v<v50::CompactSolver,Solver>){
            const auto& d=solver.compact_diagnostics();
            result.max_stage_residual=std::max(result.max_stage_residual,d.max_stage_scaled_residual);
            result.max_endpoint_residual=std::max(result.max_endpoint_residual,d.max_endpoint_scaled_residual);
            result.max_hidden_scaled_residual=std::max(result.max_hidden_scaled_residual,d.max_hidden_scaled_residual);
            result.stage_unknowns=std::max(result.stage_unknowns,d.stage_unknowns);
            result.compact_stage_seconds+=d.stage_seconds;result.compact_endpoint_seconds+=d.endpoint_seconds;
            result.compact_stage_factorizations+=d.stage_factorizations;result.compact_endpoint_factorizations+=d.endpoint_factorizations;
            result.global_stage_unknowns=std::max(result.global_stage_unknowns,d.global_stage_unknowns);
            result.max_pipe_stage_unknowns=std::max(result.max_pipe_stage_unknowns,d.max_pipe_stage_unknowns);
            result.local_factorizations+=d.local_factorizations;result.global_factorizations+=d.global_factorizations;
            result.stage_regularity_factorizations+=d.stage_regularity_factorizations;
            result.stage_partition_seconds+=d.stage_partition_seconds;result.local_elimination_seconds+=d.local_elimination_seconds;
            result.global_linear_seconds+=d.global_linear_seconds;result.local_recovery_seconds+=d.local_recovery_seconds;
        }else if constexpr(std::is_base_of_v<v50::Gl2Solver,Solver>){
            const auto& d=solver.gl2_diagnostics();result.max_stage_residual=std::max(result.max_stage_residual,d.max_stage_scaled_residual);
            result.max_endpoint_residual=std::max(result.max_endpoint_residual,d.max_endpoint_scaled_residual);
            result.stage_unknowns=std::max(result.stage_unknowns,d.stage_unknowns);
        }else if constexpr(std::is_same_v<Solver,v50::MocNetworkSolver>){
            result.max_characteristic_residual=std::max(result.max_characteristic_residual,solver.moc_diagnostics().max_characteristic_residual);
            result.max_endpoint_residual=std::max(result.max_endpoint_residual,solver.moc_diagnostics().max_boundary_scaled_residual);
            result.stage_unknowns=std::max(result.stage_unknowns,solver.moc_diagnostics().global_unknowns);
        }else result.max_characteristic_residual=std::max(result.max_characteristic_residual,solver.prc_diagnostics().max_characteristic_residual);
    }
    const auto end=Clock::now();result.integration_seconds=seconds(begin,end);
    result.steps=solver.diagnostics().steps;
    if constexpr(std::is_base_of_v<v50::CompactSolver,Solver>){
        result.cumulative_storage_residual=solver.compact_diagnostics().cumulative_storage_residual;
    }else if constexpr(std::is_base_of_v<v50::Gl2Solver,Solver>){
        result.cumulative_storage_residual=solver.gl2_diagnostics().cumulative_storage_residual;
    }else if constexpr(std::is_same_v<Solver,v50::MocNetworkSolver>){
        result.cumulative_storage_residual=solver.moc_diagnostics().cumulative_storage_residual;
    }
    for(std::size_t k=0;k<n.pipes.size();++k){const auto& state=solver.state()[k];
        for(std::size_t j=0;j<state.h.size();++j)result.final_state.push_back({k,j,0,0,state.h[j],state.q_left[j],state.q_right[j]});}
    need(std::abs(solver.diagnostics().time-n.options.duration)<1e-8,"Final time differs");return result;
}
static void write_samples(const fs::path& path,const std::vector<Sample>& samples){
    auto f=file(path);f<<"time_s";for(const auto& n:monitor_names)f<<','<<n;f<<'\n';
    for(const auto& s:samples){f<<s.t;for(double h:s.h)f<<','<<h;f<<'\n';}
}
int main(int argc,char** argv){
    if(argc!=12&&argc!=13){std::cerr<<"Usage: v50_compare_integrators input.inp new_output toolkit grid.csv method dt duration sample_dt event_duration repeats warmups [legacy_ptsnet|steady_t0]\n";return 2;}
    const fs::path out=argv[2];bool created=false;
    try{
        need(!fs::exists(out)||fs::is_empty(out),"Output must be new/empty");fs::create_directories(out);created=true;
        Eigen::setNbThreads(1);
        v50::EpanetImportOptions options;options.wave_speed=1000;options.toolkit_library=argv[3];
        options.allow_hazen_williams_fixed_darcy=true;options.freeze_patterns_at_start=true;
        const std::string initialization=argc==13?argv[12]:"legacy_ptsnet";
        need(initialization=="legacy_ptsnet"||initialization=="steady_t0","Unknown initialization mode");
        options.ptsnet_compatibility=true;options.ptsnet_initial_advance=initialization=="legacy_ptsnet";
        options.require_initial_equilibrium=initialization=="steady_t0";
        const auto import_begin=Clock::now();auto imported=v50::read_epanet(argv[1],options);const double import_seconds=seconds(import_begin,Clock::now());
        auto& n=imported.network;n.options.dt=std::stod(argv[6]);n.options.duration=std::stod(argv[7]);
        n.options.cavitation=v50::Cavitation::None;n.options.allow_subvapor=true;
        const std::string method=argv[5];need(method=="prc"||method=="gl2"||method=="midpoint"||method=="moc"||method=="compact_cn"||method=="compact_gl2"||method=="compact_gl2_full"||method=="compact_cn_full","Unknown method");
        const double sample_dt=std::stod(argv[8]),event_duration=std::stod(argv[9]);
        const int repeats=std::stoi(argv[10]),warmups=std::stoi(argv[11]);
        need(repeats>0&&warmups>=0&&event_duration>=0,"Invalid repeat/event count");
        std::map<std::string,int> pipe_ids;for(const auto& p:imported.pipe_ids)pipe_ids[p.original_id]=p.internal_id;
        std::map<int,std::size_t> index;for(std::size_t k=0;k<n.pipes.size();++k)index[n.pipes[k].id]=k;
        std::ifstream grid(argv[4]);need(bool(grid),"Missing grid input");std::string line;std::getline(grid,line);
        need(line=="pipe_id,reaches,wave_speed_ms","Bad grid header");std::map<int,bool> seen;
        while(std::getline(grid,line)){if(line.empty())continue;const auto f=fields(line);need(f.size()==3&&pipe_ids.count(f[0]),"Bad grid row");
            auto& p=n.pipes[index.at(pipe_ids.at(f[0]))];need(!seen[p.id],"Duplicate grid pipe");seen[p.id]=true;
            p.reaches=std::stoi(f[1]);p.wave_speed=std::stod(f[2]);}
        need(seen.size()==n.pipes.size(),"Grid must specify every pipe");
        int valve=-1;for(const auto& id:imported.valve_ids)if(id.original_id=="VALVE-179")valve=id.internal_id;
        need(valve>0,"Case requires VALVE-179");
        for(auto& v:n.resistance_valves)if(v.id==valve){
            // Analytic smooth endpoint-compatible ramp: identical law is used by
            // PRC endpoint evaluation and GL2 stage-time evaluation.
            if(event_duration>0){v.smooth_ramp.enabled=true;v.smooth_ramp.start=1.;v.smooth_ramp.duration=event_duration;v.smooth_ramp.final_conductance=.5;}
        }
        imported.write_metadata(out/"initial");const auto p=probes(imported);
        std::vector<Result> runs;for(int i=-warmups;i<repeats;++i){
            Result r;
            if(method=="prc")r=solve<v50::PrcSolver>(n,p,sample_dt);
            else if(method=="midpoint")r=solve<MidpointSolver>(n,p,sample_dt);
            else if(method=="moc")r=solve<v50::MocNetworkSolver>(n,p,sample_dt);
            else if(method=="compact_cn")r=solve<CompactCnSolver>(n,p,sample_dt);
            else if(method=="compact_gl2")r=solve<v50::CompactSolver>(n,p,sample_dt);
            else if(method=="compact_gl2_full")r=solve<CompactGl2FullSolver>(n,p,sample_dt);
            else if(method=="compact_cn_full")r=solve<CompactCnFullSolver>(n,p,sample_dt);
            else r=solve<v50::Gl2Solver>(n,p,sample_dt);
            if(i>=0)runs.push_back(std::move(r));
        }
        // No CSV or console output occurs inside any integration timing region.
        write_samples(out/"native_heads.csv",runs.front().native);write_samples(out/"common_heads.csv",runs.front().common);
        {auto f=file(out/"post_constructor_initial_state.csv");f<<"pipe_index,point_index,supplied_head_m,supplied_flow_m3s,head_m,q_left_m3s,q_right_m3s\n";
         for(const auto& v:runs.front().initial)f<<v.pipe<<','<<v.index<<','<<v.supplied_h<<','<<v.supplied_q<<','<<v.h<<','<<v.q_left<<','<<v.q_right<<'\n';}
        {auto f=file(out/"post_constructor_initial_nodes.csv");f<<"node_id,supplied_head_m,head_m\n";for(const auto& v:runs.front().initial_nodes)f<<v.id<<','<<v.supplied_h<<','<<v.h<<'\n';}
        {auto f=file(out/"post_constructor_initial_devices.csv");f<<"kind,device_id,supplied_flow_m3s,flow_m3s\n";for(const auto& v:runs.front().initial_devices)f<<v.kind<<','<<v.id<<','<<v.supplied_q<<','<<v.q<<'\n';}
        {auto f=file(out/"final_state.csv");f<<"pipe_index,point_index,head_m,q_left_m3s,q_right_m3s\n";
         for(const auto& v:runs.front().final_state)f<<v.pipe<<','<<v.index<<','<<v.h<<','<<v.q_left<<','<<v.q_right<<'\n';}
        auto times=file(out/"timing.csv");times<<"repeat,setup_seconds,integration_seconds,steps,max_cfl,min_pressure_head_m,max_pressure_head_m,max_node_residual_m3s,max_stage_scaled_residual,max_endpoint_scaled_residual,cumulative_storage_residual_m3,max_characteristic_residual_m3s,stage_unknowns,initial_projection_seconds,initial_projection_scaled_residual,max_hidden_scaled_residual,compact_stage_seconds,compact_endpoint_seconds,compact_stage_factorizations,compact_endpoint_factorizations,max_whole_grid_head_deviation_m,global_stage_unknowns,max_pipe_stage_unknowns,local_factorizations,global_factorizations,stage_regularity_factorizations,stage_partition_seconds,local_elimination_seconds,global_linear_seconds,local_recovery_seconds\n";
        double max_repeat_difference=0;for(std::size_t i=0;i<runs.size();++i){const auto& r=runs[i];
            need(r.native.size()==runs.front().native.size(),"Repeat step counts differ");
            for(std::size_t k=0;k<r.native.size();++k)for(std::size_t j=0;j<5;++j)max_repeat_difference=std::max(max_repeat_difference,std::abs(r.native[k].h[j]-runs.front().native[k].h[j]));
            times<<i<<','<<r.setup_seconds<<','<<r.integration_seconds<<','<<r.steps<<','<<r.max_cfl<<','<<r.min_pressure<<','<<r.max_pressure<<','<<r.max_node_residual<<','<<r.max_stage_residual<<','<<r.max_endpoint_residual<<','<<r.cumulative_storage_residual<<','<<r.max_characteristic_residual<<','<<r.stage_unknowns<<','<<r.initial_projection_seconds<<','<<r.initial_projection_scaled_residual<<','<<r.max_hidden_scaled_residual<<','<<r.compact_stage_seconds<<','<<r.compact_endpoint_seconds<<','<<r.compact_stage_factorizations<<','<<r.compact_endpoint_factorizations<<','<<r.max_head_deviation<<','<<r.global_stage_unknowns<<','<<r.max_pipe_stage_unknowns<<','<<r.local_factorizations<<','<<r.global_factorizations<<','<<r.stage_regularity_factorizations<<','<<r.stage_partition_seconds<<','<<r.local_elimination_seconds<<','<<r.global_linear_seconds<<','<<r.local_recovery_seconds<<'\n';
        }
        auto summary=file(out/"summary.json");summary<<"{\n\"status\":\"completed\",\n\"method\":\""<<method<<"\",\n\"dt_s\":"<<n.options.dt
            <<",\n\"duration_s\":"<<n.options.duration<<",\n\"common_sample_dt_s\":"<<sample_dt<<",\n\"event_start_s\":1,\n\"event_duration_s\":"<<event_duration
            <<",\n\"final_conductance\":"<<(event_duration>0?.5:1)<<",\n\"import_seconds_excluded\":"<<import_seconds<<",\n\"warmups_excluded\":"<<warmups
            <<",\n\"repetitions\":"<<repeats<<",\n\"max_repeat_head_difference_m\":"<<max_repeat_difference
            <<",\n\"max_initial_head_change_m\":"<<runs.front().max_initial_head_change
            <<",\n\"max_initial_flow_change_m3s\":"<<runs.front().max_initial_flow_change
            <<",\n\"initialization_mode\":\""<<initialization<<"\",\n\"epanet_hydraulic_time_s\":"<<imported.hydraulic_time
            <<",\n\"initial_equilibrium_checked\":"<<(imported.initial_equilibrium_checked?"true":"false")
            <<",\n\"initial_pipe_momentum_head_residual_m\":"<<imported.max_pipe_momentum_head_residual_m
            <<",\n\"initial_device_head_residual_m\":"<<imported.max_device_head_residual_m
            <<",\n\"max_whole_grid_head_deviation_m\":"<<runs.front().max_head_deviation
            <<",\n\"node_count\":"<<n.nodes.size()<<",\n\"pipe_count\":"<<n.pipes.size()
            <<",\n\"timing_scope\":\"constructor separate; integration includes solver step, identical native five-head storage and whole-grid pressure scan; all file I/O and postprocessing excluded\",\n"
            <<"\"scope\":\"synthetic TNET3-derived single-phase case, fixed tank heads and constant-speed pump curves, no experimental validation\"\n}\n";
        std::cout<<method<<" completed: "<<runs.front().steps<<" steps, "<<runs.front().integration_seconds<<" s integration\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';if(created){auto f=file(out/"failure.txt");f<<e.what()<<'\n';}return 1;}
}
