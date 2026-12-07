#include "v50/epanet.hpp"
#include "v50/prc.hpp"
#include <iostream>
#include <stdexcept>
#ifndef V50_SOURCE_ROOT
#define V50_SOURCE_ROOT "."
#endif
static void check(bool ok,const char* what){if(!ok)throw std::runtime_error(what);}
int main(){
    try{
        v50::EpanetImportOptions o;o.wave_speed=1000;o.allow_hazen_williams_fixed_darcy=true;o.freeze_patterns_at_start=true;
        const auto path=std::filesystem::path(V50_SOURCE_ROOT)/"benchmarks/data/ptsnet/TNET3.inp";
        bool rejected=false;try{v50::read_epanet(path,o);}catch(const std::exception& e){const std::string s=e.what();if(s.find("cannot load")!=std::string::npos){std::cout<<"SKIP: "<<s<<'\n';return 77;}rejected=s.find("tank")!=std::string::npos;}
        check(rejected,"Default importer must still reject unsupported devices");o.ptsnet_compatibility=true;
        const auto r=v50::read_epanet(path,o);auto n=r.network;
        check(n.nodes.size()==129&&n.pipes.size()==168,"TNET3 original topology counts");
        check(n.constant_speed_pumps.size()==2&&n.resistance_valves.size()==8,"device counts");
        check(r.max_junction_balance_m3s<1e-7,"all original device fluxes enter initial nodal balance within measured EPANET tolerance");
        int tanks=0,reverse=0;for(const auto& v:n.resistance_valves)reverse+=v.initial_flow<0;for(const auto& v:n.nodes)tanks+=v.fixed_head_tank;
        check(tanks==2&&reverse==3,"fixed tanks and reverse-oriented valves preserved");
        for(const auto& p:n.constant_speed_pumps){const double h=p.head_a0+p.initial_flow*(p.head_a1+p.head_a2*p.initial_flow);check(std::abs(h-r.node_heads_m[p.downstream_node-1]+r.node_heads_m[p.upstream_node-1])<1e-9,"pump curve preserves exact EPANET operating gain");}
        for(const auto& p:n.pipes)check(p.initial_head_start==r.node_heads_m[p.start_node-1]&&p.initial_head_end==r.node_heads_m[p.end_node-1],"pipe head snapshot unmodified");
        n.options.dt=.005;n.options.duration=.05;n.options.reaches=4;n.options.allow_subvapor=false;
        v50::PrcSolver solver(n);const auto initial=solver.state();solver.run();
        double dh=0,dq=0;for(std::size_t k=0;k<initial.size();++k)for(std::size_t j=0;j<initial[k].h.size();++j){dh=std::max(dh,std::abs(initial[k].h[j]-solver.state()[k].h[j]));dq=std::max(dq,std::abs(initial[k].q_right[j]-solver.state()[k].q_right[j]));}
        std::cout<<"TNET3 initial-only tolerance="<<n.options.initial_continuity_tolerance<<", max no-event dH="<<dh<<", dQ="<<dq<<'\n';
        check(dh<.005&&dq<1e-7,"full TNET3 no-event equilibrium (includes toolkit residual)");
        check(solver.prc_diagnostics().max_pump_head_residual<1e-6,"pump discrete residual");
        check(solver.prc_diagnostics().max_valve_head_residual<1e-6,"valve discrete residual");
        auto steady_options=o;steady_options.require_initial_equilibrium=true;
        const auto steady=v50::read_epanet(path,steady_options);
        check(steady.hydraulic_time==0&&steady.initial_equilibrium_checked,"ordinary audited EPANET t=0 snapshot");
        check(steady.max_pipe_momentum_head_residual_m<1e-6&&steady.max_device_head_residual_m<1e-6,"steady signed momentum and device head audit");
        for(std::size_t i=0;i<steady.network.pipes.size();++i)
            check(steady.network.pipes[i].initial_flow==steady.toolkit_pipe_flows_m3s[i],"steady path preserves raw toolkit pipe flows including near-zero values");
        auto steady_network=steady.network;steady_network.options.dt=.02;steady_network.options.duration=20;steady_network.options.reaches=4;
        v50::PrcSolver steady_solver(steady_network);const auto steady_start=steady_solver.state();double hold_dh=0,hold_dq=0,hold_flow_head=0;
        steady_solver.run([&](const auto&,const auto& states,const auto&){
            for(std::size_t k=0;k<states.size();++k)for(std::size_t j=0;j<states[k].h.size();++j){
                hold_dh=std::max(hold_dh,std::abs(states[k].h[j]-steady_start[k].h[j]));
                hold_dq=std::max(hold_dq,std::abs(states[k].q_right[j]-steady_start[k].q_right[j]));
                // Scale flow drift by acoustic impedance; a fixed discharge
                // tolerance would assign different physical meaning to each D.
                hold_flow_head=std::max(hold_flow_head,steady_network.pipes[k].wave_speed
                    /(steady_network.options.gravity*steady_network.pipes[k].area())
                    *std::abs(states[k].q_right[j]-steady_start[k].q_right[j]));
            }
        });
        std::cout<<"Audited EPANET t=0: pipe head residual="<<steady.max_pipe_momentum_head_residual_m
                 <<", node balance="<<steady.max_junction_balance_m3s<<", 20s full-grid hold dH="<<hold_dh<<", dQ="<<hold_dq<<", flow-equivalent head="<<hold_flow_head<<'\n';
        check(hold_dh<.001,"audited TNET3 no-event head preservation for20s below1mm on all grid points");
        check(hold_flow_head<.01,"no-event flow drift in characteristic head units below1cm");
        steady_options.ptsnet_initial_advance=true;rejected=false;
        try{v50::read_epanet(path,steady_options);}catch(const std::exception& e){rejected=std::string(e.what()).find("without PTSNet initial advance")!=std::string::npos;}
        check(rejected,"equilibrium requirement rejects the inconsistent historical advance sequence");
        o.ptsnet_initial_advance=true;const auto upstream=v50::read_epanet(path,o);
        check(upstream.hydraulic_time==1800,"pinned PTSNet last hydraulic solve time");
        check(!upstream.initial_equilibrium_checked&&upstream.max_pipe_momentum_head_residual_m>.2,"historical source disequilibrium is retained and explicitly quantified");
        const std::vector<std::pair<std::string,double>> reference{{"JUNCTION-30",264.10514443359375},{"JUNCTION-16",263.3543251464536},{"JUNCTION-20",263.35756215820317},{"JUNCTION-45",353.94703518737737},{"JUNCTION-90",264.04127045656946}};
        for(const auto& [id,h]:reference){bool found=false;for(std::size_t i=0;i<upstream.node_ids.size();++i)if(upstream.node_ids[i].original_id==id){found=true;check(std::abs(upstream.node_heads_m[i]-h)<2e-5,"upstream public initial head reproduced within toolkit-version precision");}check(found,"public monitor exists");}
        int normalized=0;for(std::size_t i=0;i<upstream.network.pipes.size();++i){const auto& p=upstream.network.pipes[i];const double raw=upstream.toolkit_pipe_flows_m3s.at(i);if(std::abs(raw)<1e-6){++normalized;check(p.initial_flow==0&&p.friction_flag==.035,"upstream low-flow normalization recorded");}else check(p.initial_flow==raw,"ordinary source flow unchanged");}
        check(normalized>0,"public input exercises low-flow branch");
        std::cout<<"TNET3 EPANET device integration passed; no-event max dH="<<dh<<" m, dQ="<<dq<<" m3/s\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
