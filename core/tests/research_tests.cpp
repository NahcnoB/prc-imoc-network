#include "v50/research.hpp"
#include "v50/prc.hpp"
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <chrono>

namespace {
int checks=0;
void check(bool ok,const char* why){++checks;if(!ok)throw std::runtime_error(why);}
v50::EpanetImportResult fixture() {
    using namespace v50;EpanetImportResult r;
    Pipe p;p.id=7;p.start_node=2;p.end_node=19;p.length=1000;p.diameter=.5;p.wave_speed=1000;
    p.initial_head_start=p.initial_head_end=400;p.initial_flow=.1;p.friction_flag=0;
    Node a;a.id=2;a.kind=NodeKind::Reservoir;a.reservoir_head=400;a.starts={7};
    Node b;b.id=19;b.demand=.1;b.ends={7};
    r.network.pipes={p};r.network.nodes={a,b};r.pipe_ids={{7,"P-a"}};r.node_ids={{2,"R-main"},{19,"J-end"}};return r;
}
}
int main() {
    using namespace v50;
    const auto dir=std::filesystem::temp_directory_path()/ ("v50-research-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        std::filesystem::create_directories(dir);
        auto file=dir/"transient.cfg";
        {std::ofstream f(file);f<<"dt=.05\nduration=.2\nreaches=20\nwave_speed=1000\nreservoir_port_elevation.R-main=0\npipe_reaches.P-a=20\ndemand_ramp.J-end=0,0,0\noutput_every=3\n";}
        auto c=read_research_config(file);auto r=fixture();r.network.options.density=1010;r.network.options.viscosity=1.23e-6;apply_research_config(r,c);
        check(r.network.options.density==1010&&r.network.options.viscosity==1.23e-6,"EPANET fluid properties replaced by sidecar defaults");
        check(r.network.pipes[0].initial_flow==.1&&r.network.pipes[0].initial_head_end==400,"EPANET initial hydraulic state changed during configuration");
        check(r.network.nodes[1].demand_at(0)==.1&&r.network.nodes[1].demand_at(.01)==0,"instantaneous withdrawal event timing");
        Solver explicit_solver(r.network);PrcSolver prc(r.network);
        check(explicit_solver.state()[0].h.size()==21&&prc.state()[0].h.size()==21,"fixed grid not shared");
        int observed=0;prc.run([&](double,const auto&,const auto&){++observed;});
        check(observed==5,"observer must see every step independently of output_every");
        const double expected=400+1000*.1/(9.81*r.network.pipes[0].area());
        check(std::abs(prc.state()[0].h.back()-expected)<1e-8,"EPANET-state sudden withdrawal Joukowsky response");
        r.network.options.dt=.025;Solver refined(r.network);check(refined.state()[0].h.size()==21,"time refinement changed fixed mesh");
        bool threw=false;r=fixture();auto missing=c;missing.reservoir_port_elevations.clear();
        try{apply_research_config(r,missing);}catch(const std::exception&){threw=true;}check(threw,"missing reservoir port elevation must not be invented");
        threw=false;r=fixture();auto bad=c;bad.pipe_reaches["not-a-pipe"]=10;
        try{apply_research_config(r,bad);}catch(const std::exception&){threw=true;}check(threw,"unknown external EPANET ID accepted");
        {std::ofstream f(file);f<<"dt=.05\nduration=1\nreaches=20\nwave_speed=1000\nwave_speed=900\n";}
        threw=false;try{read_research_config(file);}catch(const std::exception&){threw=true;}check(threw,"duplicate option accepted");
        DemandRamp ramp;ramp.enabled=true;ramp.start=1;ramp.duration=2;ramp.multiplier=0;
        check(ramp.factor(.5)==1&&ramp.factor(1)==1&&ramp.factor(2)==.5&&ramp.factor(3)==0,"finite withdrawal ramp");
        std::filesystem::remove_all(dir);std::cout<<"Research integration tests passed: "<<checks<<" checks\n";return 0;
    }catch(const std::exception& e){std::filesystem::remove_all(dir);std::cerr<<e.what()<<'\n';return 1;}
}
