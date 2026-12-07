#include "v50/gl2.hpp"
#include "v50/prc.hpp"
#include <algorithm>
#include <complex>
#include <iostream>
#include <stdexcept>

namespace {
int checks=0;
void check(bool ok,const std::string& msg) {++checks;if(!ok) throw std::runtime_error(msg);}
void near(double a,double b,double tol,const std::string& msg) {
    check(std::isfinite(a)&&std::abs(a-b)<=tol,msg+": "+std::to_string(a)+" vs "+std::to_string(b));
}
template<class F> void rejected(F f,const std::string& msg) {
    bool threw=false;try{f();}catch(const std::exception&){threw=true;}check(threw,msg);
}
void connect(v50::Network& n) {
    for(auto& v:n.nodes){v.starts.clear();v.ends.clear();}
    for(const auto& p:n.pipes)for(auto& v:n.nodes){if(v.id==p.start_node)v.starts.push_back(p.id);if(v.id==p.end_node)v.ends.push_back(p.id);}
}
v50::Network base() {
    v50::Network n;n.options.cavitation=v50::Cavitation::None;n.options.friction=v50::Friction::Fixed;
    n.options.duration=.8;n.options.dt=.1;return n;
}
v50::Node node(int id,double h,bool fixed=false) {
    v50::Node n;n.id=id;n.initial_head=h;n.reservoir_head=h;if(fixed)n.kind=v50::NodeKind::Reservoir;return n;
}
v50::Pipe pipe(int id,int u,int d,double hu,double hd,double q,int cells=4) {
    v50::Pipe p;p.id=id;p.start_node=u;p.end_node=d;p.length=100;p.diameter=.2;p.wave_speed=200;
    p.friction_flag=0;p.initial_head_start=hu;p.initial_head_end=hd;p.initial_flow=q;p.reaches=cells;return p;
}
v50::Network ring(int count,int mode=1) {
    auto n=base();
    for(int i=0;i<count;++i)n.nodes.push_back(node(i+1,100+std::cos(2*v50::pi*mode*i/count)));
    for(int i=0;i<count;++i){
        auto p=pipe(i+1,i+1,(i+1)%count+1,n.nodes[i].initial_head,n.nodes[(i+1)%count].initial_head,0,1);
        p.length=1000./count;p.wave_speed=1000;n.pipes.push_back(p);
    }
    connect(n);return n;
}
double projection(const v50::Gl2Solver& s,int mode=1) {
    const int count=static_cast<int>(s.state().size());double numerator=0,denominator=0;
    for(int i=0;i<count;++i){const double c=std::cos(2*v50::pi*mode*i/count);numerator+=(s.state()[i].h.front()-100)*c;denominator+=c*c;}
    return numerator/denominator;
}
double energy(const v50::Gl2Solver& s) {
    double e=0;const auto& n=s.network();
    for(std::size_t k=0;k<s.state().size();++k){const auto& p=s.state()[k];
        for(std::size_t j=0;j+1<p.h.size();++j){
            e+=.25*n.options.gravity*p.area*p.dx/(p.speed*p.speed)*
               ((p.h[j]-100)*(p.h[j]-100)+(p.h[j+1]-100)*(p.h[j+1]-100));
            const double q=s.cell_flows()[k][j];e+=.5*p.dx/(n.options.gravity*p.area)*q*q;
        }
    }return e;
}
v50::Network valve_case() {
    auto n=base();n.options.duration=1;n.options.dt=.025;const double q=std::sqrt(10./5000);
    n.nodes={node(1,100,true),node(2,100),node(3,90),node(4,90,true)};
    n.pipes={pipe(1,1,2,100,100,q),pipe(2,3,4,90,90,q)};
    v50::ResistanceValve v;v.id=71;v.upstream_node=2;v.downstream_node=3;v.resistance=5000;v.initial_flow=q;
    v.smooth_ramp={true,.1,.5,.5};n.resistance_valves={v};connect(n);return n;
}
v50::Network pump_case() {
    auto n=base();n.options.duration=.8;n.options.dt=.04;const double q=.02;
    n.nodes={node(1,100,true),node(2,100),node(3,136),node(4,136)};
    n.pipes={pipe(1,1,2,100,100,q),pipe(2,3,4,136,136,q)};
    v50::ConstantSpeedPump p;p.id=61;p.upstream_node=2;p.downstream_node=3;p.head_a0=40;p.head_a2=-10000;p.initial_flow=q;
    n.constant_speed_pumps={p};n.nodes.back().demand=q;n.nodes.back().pressure_dependent_demand=true;
    n.nodes.back().demand_coefficient=q/std::sqrt(136.);connect(n);return n;
}
}

int main(){
    using namespace v50;
    try {
        // Independent Fourier/Padé oracle includes even-grid Nyquist and loops.
        for(auto method:{Gl2Method::Midpoint,Gl2Method::GaussLegendre4})for(int mode:{1,7,12}) {
            auto n=ring(24,mode);n.options.duration=.2;n.options.dt=.04;Gl2Solver s(n,method);
            const double omega=48*std::sin(pi*mode/24),initial_energy=energy(s);
            const std::complex<double> z(0,omega*n.options.dt);
            const auto amp=method==Gl2Method::Midpoint?(1.+z/2.)/(1.-z/2.):(1.+z/2.+z*z/12.)/(1.-z/2.+z*z/12.);
            s.run();near(projection(s,mode),std::real(std::pow(amp,5)),3e-9,"network Fourier amplification");
            near(energy(s)/initial_energy,1,2e-9,"closed network quadratic energy");
            check(s.diagnostics().max_junction_residual<2e-10,"reconstructed port continuity");
        }
        // Fixed-space error: isolate temporal order against exact semidiscrete wave.
        for(auto method:{Gl2Method::Midpoint,Gl2Method::GaussLegendre4}) {
            double previous=0;
            for(double dt:{.1,.05,.025,.0125}) {
                auto n=ring(24);n.options.dt=dt;Gl2Solver s(n,method);s.run();
                const double exact=std::cos(48*std::sin(pi/24)*n.options.duration);
                const double err=std::abs(projection(s)-exact);
                if(previous){const double ratio=previous/err;check(method==Gl2Method::Midpoint?(ratio>3.5&&ratio<4.5):(ratio>14&&ratio<18),"fixed-space temporal convergence order");}
                previous=err;
            }
        }
        // Fourth-order time integration does not remove second-order spatial error.
        double previous=0;
        for(int count:{16,32,64}) {
            auto n=ring(count);n.options.duration=.3;n.options.dt=.005;Gl2Solver s(n);s.run();
            const double err=std::abs(projection(s)-std::cos(2*pi*n.options.duration));
            if(previous)check(previous/err>3.8&&previous/err<4.2,"overall second-order spatial convergence");previous=err;
        }
        // Exact end-time algebraic laws, independent of stage residual bookkeeping.
        for(auto method:{Gl2Method::Midpoint,Gl2Method::GaussLegendre4}) {
            auto n=valve_case();Gl2Solver s(n,method);
            s.run([&](double t,const auto& state,const auto&){
                const auto& v=s.resistance_valve_state().front();const double k=n.resistance_valves[0].conductance_at(t);
                near(v.upstream_head-v.downstream_head,5000*v.flow*std::abs(v.flow)/(k*k),2e-7,"endpoint nonlinear valve constraint");
                near(state[0].q_left.back(),v.flow,2e-10,"valve upstream port reconstruction");
                near(state[1].q_right.front(),v.flow,2e-10,"valve downstream port reconstruction");
            });
            auto p=pump_case();p.nodes.back().demand_ramp={true,0,.4,1.2};Gl2Solver ps(p,method);
            ps.run([&](double t,const auto& state,const auto&){const auto& pump=ps.pump_state().front();
                near(pump.downstream_head-pump.upstream_head,40-10000*pump.flow*pump.flow,2e-7,"endpoint quadratic pump constraint");
                near(state.back().q_left.back(),p.nodes.back().demand_at(t,state.back().h.back()),2e-10,"endpoint PDD constraint");
            });
        }
        // Reversing pipe coordinates must not alter a physical solution.
        {
            auto n=pump_case();n.nodes.back().demand_ramp={true,0,.4,1.1};
            auto reverse=n;for(auto& p:reverse.pipes){std::swap(p.start_node,p.end_node);std::swap(p.initial_head_start,p.initial_head_end);p.initial_flow=-p.initial_flow;}connect(reverse);
            Gl2Solver a(n),b(reverse);a.run();b.run();
            for(std::size_t k=0;k<a.state().size();++k)for(std::size_t j=0;j<a.state()[k].h.size();++j){
                const auto r=a.state()[k].h.size()-1-j;near(a.state()[k].h[j],b.state()[k].h[r],2e-8,"orientation head");
                near(a.state()[k].q_left[j],-b.state()[k].q_right[r],2e-10,"orientation flow");
            }
        }
        // A genuine branching junction: dynamic end demands and exact port balance.
        {
            auto n=base();n.nodes={node(1,100,true),node(2,100),node(3,100),node(4,100)};
            n.pipes={pipe(1,1,2,100,100,.04),pipe(2,2,3,100,100,.02),pipe(3,2,4,100,100,.02)};
            n.pipes[2].length=150;n.pipes[2].reaches=6;
            n.nodes[2].demand=n.nodes[3].demand=.02;n.nodes[2].demand_ramp={true,0,.4,1.2};connect(n);
            Gl2Solver s(n);s.run([&](double t,const auto& p,const auto&){
                near(p[0].h.back(),p[1].h.front(),0,"shared branch head");
                near(p[1].h.front(),p[2].h.front(),0,"all branch heads shared");
                near(p[0].q_left.back(),p[1].q_right.front()+p[2].q_right.front(),2e-10,"three-pipe junction balance");
                near(p[1].q_left.back(),n.nodes[2].demand_at(t),2e-10,"changing branch withdrawal");
            });
        }
        // Fixed Darcy source preserves a sloping steady head profile exactly.
        {
            auto n=base();const double q=.01;auto p=pipe(1,1,2,100,100,q,8);p.friction_flag=.02;
            const double u=q/p.area();p.initial_head_end=100-.02*p.length*u*u/(2*n.options.gravity*p.diameter);
            n.nodes={node(1,100,true),node(2,p.initial_head_end)};n.nodes.back().demand=q;n.nodes.back().elevation=30;n.pipes={p};connect(n);
            Gl2Solver s(n);const auto before=s.state();s.run();
            for(std::size_t j=0;j<before[0].h.size();++j){near(s.state()[0].h[j],before[0].h[j],2e-9,"Darcy steady head");near(s.state()[0].q_left[j],q,2e-11,"Darcy steady flow");}
        }
        // A zero-volume node isolated by two closed valves has no unique head.
        // Residual zero must not be accepted as an index-one algebraic system.
        {
            auto n=valve_case();n.nodes.push_back(node(5,95));
            for(auto& p:n.pipes)p.initial_flow=0;
            auto& v=n.resistance_valves.front();v.downstream_node=5;v.initial_flow=0;v.smooth_ramp.enabled=false;v.conductance={{0,1},{0,0}};
            auto v2=v;v2.id=72;v2.upstream_node=5;v2.downstream_node=3;n.resistance_valves.push_back(v2);connect(n);
            rejected([&]{Gl2Solver s(n);},"singular closed-device topology rejected even with zero residual");
        }
        // A failure after attempting nonlinear stages must not commit partial data.
        {
            auto n=pump_case();n.nodes.back().demand_ramp={true,0,0,1000};Gl2Solver s(n);const auto before=s.state();const auto q=s.cell_flows();
            rejected([&]{s.step(2);},"invalid nonlinear stage is rejected");near(s.diagnostics().time,0,0,"nonlinear failure time unchanged");
            check(s.cell_flows()==q,"nonlinear failure preserves cell flows");
            for(std::size_t k=0;k<before.size();++k)check(s.state()[k].h==before[k].h&&s.state()[k].q_left==before[k].q_left,"nonlinear failure preserves pipe state");
        }
        {
            auto n=pump_case();Gl2Solver s(n);const auto before=s.state();s.run();
            for(std::size_t k=0;k<before.size();++k)for(std::size_t j=0;j<before[k].h.size();++j)near(s.state()[k].h[j],before[k].h[j],2e-8,"steady network state preserved");
            const auto after=s.state();const auto time=s.diagnostics().time;
            rejected([&]{s.step(-1);},"negative step rejected");near(s.diagnostics().time,time,0,"failure time unchanged");
            for(std::size_t k=0;k<after.size();++k)check(s.state()[k].h==after[k].h&&s.state()[k].q_left==after[k].q_left,"failure state unchanged");
        }
        // Analytic forcing must be shared exactly by PRC and GL2.
        {
            auto n=valve_case();const auto& v=n.resistance_valves[0];near(v.conductance_at(.1),1,0,"ramp start");near(v.conductance_at(.35),.75,1e-15,"ramp midpoint");near(v.conductance_at(.6),.5,0,"ramp end");
            n.resistance_valves[0].conductance={{0,1},{1,.5}};
            rejected([&]{PrcSolver s(n);},"conflicting smooth/tabulated forcing rejected");
            n=valve_case();n.resistance_valves[0].smooth_ramp.duration=0;rejected([&]{Gl2Solver s(n);},"zero smooth duration rejected");
        }
        std::cout<<checks<<" GL2 network checks passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<"GL2 test failed: "<<e.what()<<'\n';return 1;}
}
