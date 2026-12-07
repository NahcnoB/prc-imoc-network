#include "v50/hydro.hpp"
#include "v50/prc.hpp"
#include "v50/steady.hpp"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
int checks=0;
void check(bool ok,const std::string& m){++checks;if(!ok)throw std::runtime_error(m);}
template<class F>void rejects(F f,const std::string& m){bool threw=false;try{f();}catch(const std::exception&){threw=true;}check(threw,m);}
v50::EpanetImportResult fixture() {
    using namespace v50;EpanetImportResult r;auto& n=r.network;
    n.options.cavitation=Cavitation::None;n.options.friction=Friction::Fixed;n.options.dt=.05;n.options.duration=1;
    for(int i=1;i<=4;++i){Node x;x.id=i;if(i==1||i==4){x.kind=NodeKind::Reservoir;x.reservoir_head=i==1?400:300;}n.nodes.push_back(x);}
    for(int i=1;i<=3;++i){Pipe p;p.id=i;p.start_node=i;p.end_node=i+1;p.length=100;p.diameter=1;p.wave_speed=1000;p.friction_flag=0;p.reaches=2;p.initial_flow=1;p.initial_head_start=i==3?300:400;p.initial_head_end=i==1?400:300;n.pipes.push_back(p);n.nodes[i-1].starts.push_back(i);n.nodes[i].ends.push_back(i);}
    r.pipe_ids={{1,"upper"},{2,"equiv,unit"},{3,"lower"}};return r;
}
void write(const std::filesystem::path& dir,double q11=.1) {
    std::ofstream t(dir/"turbines.csv");t<<std::setprecision(17)<<"turbine_id,epanet_equivalent_link_id,runner_diameter_m,inlet_area_m2,outlet_area_m2,inertia_kg_m2,initial_rpm,viscous_drag_nm_s\n7,\"equiv,unit\",1,1,1,100,"<<10*60/(2*v50::pi)<<",0\n";
    std::ofstream c(dir/"control_7.csv");c<<"time_s,gate,load_fraction\n0,1,1\n1,1,1\n";
    std::ofstream m(dir/"map_7.csv");m<<std::setprecision(17)<<"gate,n11,q11,t11\n0,0,0,0\n0,20,0,0\n1,0,"<<q11<<",0.01\n1,20,"<<q11<<",0.01\n";
}
}
int main() {
    using namespace v50;const auto dir=std::filesystem::temp_directory_path()/("v50-hydro-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        std::filesystem::create_directories(dir);write(dir);auto r=fixture();const auto before=r.network;attach_turbines(r,dir);
        check(r.network.pipes.size()==2&&r.network.turbines.size()==1,"explicit equivalent-link replacement");
        for(int k=0;k<2;++k){const auto& a=r.network.pipes[k];const auto& b=before.pipes[k==0?0:2];check(a.id==b.id&&a.initial_head_start==b.initial_head_start&&a.initial_head_end==b.initial_head_end&&a.initial_flow==b.initial_flow,"retained EPANET initial state changed");}
        check(r.pipe_ids.size()==3,"source EPANET ID map lost equivalent link");
        PrcSolver s(r.network);s.run();check(std::abs(s.turbine_state()[0].flow-1)<1e-10&&std::abs(s.turbine_state()[0].omega-10)<1e-10,"EPANET-matched steady turbine drift");
        rejects([&]{Solver e(r.network);},"explicit solver silently ignored turbine");
        rejects([&]{steady_initialize(r.network);},"steady solver silently ignored turbine");
        rejects([&]{attach_turbines(r,dir);},"duplicate attachment accepted");
        auto bad=fixture();write(dir,.2);rejects([&]{attach_turbines(bad,dir);},"initial map mismatch accepted");check(bad.network.turbines.empty()&&bad.network.pipes.size()==3,"failed attachment partially mutated input");
        write(dir);{std::ofstream m(dir/"map_7.csv",std::ios::app);m<<"1,20,0.1,0.01\n";}
        rejects([&]{auto x=fixture();attach_turbines(x,dir);},"duplicate map point accepted");
        write(dir);{std::ofstream c(dir/"control_7.csv");c<<"time_s,gate,load_fraction\n0,1,1\n0.5,1,1\n";}
        rejects([&]{auto x=fixture();attach_turbines(x,dir);},"short control coverage accepted");
        write(dir);{std::ofstream c(dir/"control_7.csv");c<<"time_s,gate,load_fraction\n0,1,0\n1,1,0\n";}
        rejects([&]{auto x=fixture();attach_turbines(x,dir);},"nonsteady initial electrical load accepted");
        std::filesystem::remove_all(dir);std::cout<<"Hydro adapter: "<<checks<<" checks passed\n";return 0;
    }catch(const std::exception& e){std::filesystem::remove_all(dir);std::cerr<<e.what()<<'\n';return 1;}
}
