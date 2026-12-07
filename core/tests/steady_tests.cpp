#include "v50/steady.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace v50;
namespace {
void check(bool value,const std::string& message) {if(!value) throw std::runtime_error(message);}
void near(double a,double b,double tolerance,const std::string& message) {check(std::abs(a-b)<=tolerance,message);}
Node node(int id,NodeKind kind,double value) {
    Node n;n.id=id;n.kind=kind;
    if(kind==NodeKind::Reservoir) n.reservoir_head=value;else n.demand=value;
    return n;
}
Pipe pipe(int id,int from,int to,double f=.02) {
    Pipe p;p.id=id;p.start_node=from;p.end_node=to;p.length=100;p.diameter=.1;
    p.friction_flag=f;p.initial_head_start=0;p.initial_head_end=0;p.initial_flow=0;
    return p;
}
double resistance(const Pipe& p,double gravity) {return p.friction_flag*p.length/(2*gravity*p.diameter*p.area()*p.area());}
void conserved(const Network& n) {
    for(const auto& v:n.nodes) if(v.kind==NodeKind::Junction) {
        double residual=v.demand;
        for(const auto& p:n.pipes) {
            if(p.start_node==v.id) residual+=p.initial_flow;
            if(p.end_node==v.id) residual-=p.initial_flow;
        }
        near(residual,0,2e-10,"independent node continuity");
    }
    for(const auto& p:n.pipes) if(n.options.friction==Friction::Fixed) {
        const double drop=resistance(p,n.options.gravity)*p.initial_flow*std::abs(p.initial_flow);
        near(p.initial_head_start-p.initial_head_end,drop,2e-7,"independent signed Darcy loss");
    }
}
template<class F> void throws(F f,const std::string& message) {
    bool threw=false;try {f();} catch(const std::runtime_error&) {threw=true;}check(threw,message);
}
}
int main() {
    try {
        Network n;n.options.friction=Friction::Fixed;
        // Arbitrary IDs, reverse-oriented pipe, reservoir comes first.
        n.nodes={node(701,NodeKind::Reservoir,100),node(-42,NodeKind::Junction,.003)};
        n.pipes={pipe(999,-42,701)};
        SteadyReport report;
        auto result=steady_initialize(n,&report);
        near(result.pipes[0].initial_flow,-.003,1e-12,"reverse demand flow");
        near(result.pipes[0].initial_head_start,100-resistance(n.pipes[0],9.81)*.003*.003,1e-8,"demand pipe exact head");
        conserved(result);
        check(report.max_mass_residual<=report.mass_tolerance&&report.max_head_residual<=report.head_tolerance,"report residual checks");
        near(n.pipes[0].initial_flow,0,0,"caller network preserved");
        check(result.nodes[0].ends==std::vector<int>{999}&&result.nodes[1].starts==std::vector<int>{999},"returned topology rebuilt from external IDs");

        // Parallel branches: R2=4R1 => q1=2q2 at a prescribed total demand.
        n.nodes={node(9,NodeKind::Junction,.006),node(3,NodeKind::Reservoir,100)};
        n.pipes={pipe(410,3,9,.08),pipe(52,3,9,.02)};
        result=steady_initialize(n);
        near(result.pipes[0].initial_flow,.002,1e-10,"parallel high-resistance branch");
        near(result.pipes[1].initial_flow,.004,1e-10,"parallel low-resistance branch");
        near(result.pipes[0].initial_head_end,result.pipes[1].initial_head_end,1e-12,"parallel common pressure");
        conserved(result);

        // A symmetric closed loop includes a cross-link with exactly zero flow.
        n.nodes={node(700,NodeKind::Junction,.006),node(81,NodeKind::Junction,0),
                 node(1,NodeKind::Reservoir,100),node(26,NodeKind::Junction,0)};
        n.pipes={pipe(10,1,81),pipe(30,81,700),pipe(11,1,26),pipe(31,26,700),pipe(97,81,26)};
        result=steady_initialize(n);
        for(int k=0;k<4;++k) near(result.pipes[k].initial_flow,.003,1e-9,"symmetric loop split");
        near(result.pipes.back().initial_flow,0,1e-9,"zero-flow loop cross-link");conserved(result);

        // Resting liquid: identical hydraulic heads despite elevation changes.
        n.options.friction=Friction::QuasiSteady;
        for(auto& v:n.nodes) {v.demand=0;v.elevation=7;}
        for(auto& p:n.pipes) p.initial_head_start=p.initial_head_end=100;
        result=steady_initialize(n);
        for(const auto& p:result.pipes) {near(p.initial_flow,0,1e-15,"rest flow");near(p.initial_head_end,100,1e-12,"rest head");}

        // Laminar nonzero demand has an exact Hagen-Poiseuille head loss.
        n.nodes={node(77,NodeKind::Junction,1e-5),node(78,NodeKind::Reservoir,30)};
        n.pipes={pipe(5,78,77)};n.options.viscosity=1e-6;
        result=steady_initialize(n);
        const auto& p=result.pipes[0];
        const double drop=32*1e-6*p.length*1e-5/(9.81*p.diameter*p.diameter*p.area());
        near(p.initial_flow,1e-5,1e-14,"laminar demand flow");near(p.initial_head_end,30-drop,1e-8,"laminar exact pressure");

        // Open terminal valve: pipe and valve resistances are in series.
        n.options.friction=Friction::Fixed;n.nodes={node(8,NodeKind::Reservoir,100),node(19,NodeKind::Valve,0)};
        n.nodes[1].valve.outlet_head=0;n.pipes={pipe(100,8,19)};
        n.pipes[0].initial_flow=.01;n.pipes[0].initial_head_start=100;n.pipes[0].initial_head_end=80;
        result=steady_initialize(n);
        const double valve_r=80/(.01*.01);
        const double expected=std::sqrt(100/(resistance(n.pipes[0],9.81)+valve_r));
        near(result.pipes[0].initial_flow,expected,1e-10,"terminal valve series solution");conserved(result);

        // Closed terminal valve gives exact rest without dividing by its opening.
        n.nodes[1].valve.closing_time=0;
        result=steady_initialize(n);
        near(result.pipes[0].initial_flow,0,1e-12,"closed valve flow");near(result.pipes[0].initial_head_end,100,1e-8,"closed valve head");

        // Two pipe stretches plus an inline valve.
        n.nodes={node(1,NodeKind::Reservoir,100),node(2,NodeKind::Valve,0),node(3,NodeKind::Reservoir,0)};
        n.pipes={pipe(1,1,2),pipe(2,2,3)};
        for(auto& q:n.pipes) q.initial_flow=.01;
        n.pipes[0].initial_head_start=100;n.pipes[0].initial_head_end=70;
        n.pipes[1].initial_head_start=30;n.pipes[1].initial_head_end=0;
        result=steady_initialize(n);
        const double rpipe=resistance(n.pipes[0],9.81);
        near(result.pipes[0].initial_flow,std::sqrt(100/(2*rpipe+40/.0001)),1e-10,"inline valve exact flow");
        near(result.pipes[0].initial_flow,result.pipes[1].initial_flow,1e-12,"inline valve continuity");conserved(result);

        n.nodes[2].reservoir_head=100;
        throws([&]{steady_initialize(n);},"zero final valve flow cannot retain legacy resistance");
        n.nodes[2].reservoir_head=0;

        n.nodes[1].kind=NodeKind::Pump;
        throws([&]{steady_initialize(n);},"pump must explicitly reject");
        n.nodes[1].kind=NodeKind::Junction;
        n.leaks.push_back({1,.5,.0001,.6});
        throws([&]{steady_initialize(n);},"interior leak must explicitly reject");
        n.leaks.clear();for(auto& v:n.nodes) v.kind=NodeKind::Junction;
        throws([&]{steady_initialize(n);},"unanchored network must explicitly reject");
        n.nodes[0].kind=NodeKind::Reservoir;n.nodes[0].reservoir_head=-20;
        throws([&]{steady_initialize(n);},"below-vapor liquid state must reject");
        std::cout<<"steady tests passed\n";
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
