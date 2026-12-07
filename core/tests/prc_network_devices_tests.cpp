#include "v50/prc.hpp"
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
int checks=0;
void check(bool ok,const std::string& message) {++checks;if(!ok) throw std::runtime_error(message);}
void near(double a,double b,double tol,const std::string& message) {
    check(std::isfinite(a)&&std::abs(a-b)<=tol,message+": "+std::to_string(a)+" vs "+std::to_string(b));
}
template<class F> void rejected(F f,const std::string& message) {
    bool threw=false;try {f();}catch(const std::exception&) {threw=true;}check(threw,message);
}
void connect(v50::Network& n) {
    for(auto& node:n.nodes) {node.starts.clear();node.ends.clear();}
    for(const auto& p:n.pipes) for(auto& node:n.nodes) {
        if(node.id==p.start_node) node.starts.push_back(p.id);
        if(node.id==p.end_node) node.ends.push_back(p.id);
    }
}
v50::Node node(int id,double head,bool reservoir=false) {
    v50::Node n;n.id=id;n.initial_head=head;n.reservoir_head=head;
    if(reservoir) n.kind=v50::NodeKind::Reservoir;
    return n;
}
v50::Pipe pipe(int id,int up,int down,double head,double q) {
    v50::Pipe p;p.id=id;p.start_node=up;p.end_node=down;p.length=100;p.diameter=.2;p.wave_speed=200;
    p.friction_flag=0;p.initial_head_start=p.initial_head_end=head;p.initial_flow=q;p.reaches=2;return p;
}
v50::Network base() {
    v50::Network n;n.options.cavitation=v50::Cavitation::None;n.options.friction=v50::Friction::Fixed;
    n.options.dt=.05;n.options.duration=1;return n;
}
v50::Network pump_case(bool device_only_source=false) {
    auto n=base();const double q=.02,gain=40-10000*q*q;
    n.nodes={node(1,100,true),node(2,100),node(3,100+gain),node(4,100+gain)};
    n.pipes={pipe(1,1,2,100,q),pipe(2,3,4,100+gain,q)};
    v50::ConstantSpeedPump p;p.id=61;p.upstream_node=2;p.downstream_node=3;
    p.head_a0=40;p.head_a2=-10000;p.initial_flow=q;
    if(device_only_source) {n.nodes.erase(n.nodes.begin()+1);n.pipes.erase(n.pipes.begin());p.upstream_node=1;}
    n.constant_speed_pumps={p};
    auto& end=n.nodes.back();end.demand=q;end.pressure_dependent_demand=true;end.demand_coefficient=q/std::sqrt(end.initial_head);
    connect(n);return n;
}
v50::Network valve_case(double sign=1,bool zero_resistance=false) {
    auto n=base();const double q=sign*std::sqrt(10./5000),hu=sign>0?100:90,hd=zero_resistance?hu:(sign>0?90:100);
    n.nodes={node(1,hu,true),node(2,hu),node(3,hd),node(4,hd,true)};
    n.pipes={pipe(1,1,2,hu,q),pipe(2,3,4,hd,q)};
    v50::ResistanceValve v;v.id=71;v.upstream_node=2;v.downstream_node=3;v.resistance=zero_resistance?0:5000;v.initial_flow=q;
    n.resistance_valves={v};connect(n);return n;
}
void compare_state(const v50::PrcSolver& s,const std::vector<v50::PipeState>& before) {
    check(s.state().size()==before.size(),"rollback pipe count");
    for(std::size_t k=0;k<before.size();++k) {
        check(s.state()[k].h==before[k].h,"rollback exact heads");
        check(s.state()[k].q_left==before[k].q_left&&s.state()[k].q_right==before[k].q_right,"rollback exact flows");
    }
}
}
int main() {
    using namespace v50;
    try {
        for(bool device_only:{false,true}) {
            auto n=pump_case(device_only);PrcSolver s(n);const auto initial=s.state();
            s.run();
            for(std::size_t k=0;k<initial.size();++k) for(std::size_t j=0;j<initial[k].h.size();++j) {
                near(s.state()[k].h[j],initial[k].h[j],2e-9,"pump steady head preserved");
                near(s.state()[k].q_left[j],initial[k].q_left[j],2e-11,"pump steady flow preserved");
            }
            near(s.pump_state().front().flow,.02,2e-11,"pump steady edge flow");
            near(s.pump_state().front().downstream_head-s.pump_state().front().upstream_head,36,2e-9,"pump steady quadratic head");
            check(s.prc_diagnostics().max_pump_head_residual<1e-8,"pump diagnostic in head units");
        }
        // Transient pump/emitter coupling, evaluated independently from output.
        {
            auto n=pump_case();n.nodes.back().demand_ramp={true,0,.3,1.3};PrcSolver s(n);
            s.run([&](double t,const std::vector<PipeState>& pipes,const Diagnostics&) {
                const auto& p=s.pump_state().front();const auto& c=n.constant_speed_pumps.front();
                near(p.downstream_head-p.upstream_head,c.head_a0+c.head_a1*p.flow+c.head_a2*p.flow*p.flow,2e-8,"transient pump head equation");
                near(p.flow,pipes[0].q_left.back(),2e-10,"pump inlet continuity");
                near(p.flow,pipes[1].q_right.front(),2e-10,"pump outlet continuity");
                near(pipes.back().q_left.back(),n.nodes.back().demand_at(t,pipes.back().h.back()),2e-10,"pump-fed emitter continuity");
            });
            check(std::abs(s.pump_state().front().flow-.02)>1e-5,"pump responds to changed withdrawal");
        }
        // Reverse flow and a zero-loss open valve are both physical branches.
        for(double sign:{-1.,1.}) for(bool zero_loss:{false,true}) {
            auto n=valve_case(sign,zero_loss);PrcSolver s(n);const auto original=s.state();s.run();
            for(std::size_t k=0;k<original.size();++k) for(std::size_t j=0;j<original[k].h.size();++j) {
                near(s.state()[k].h[j],original[k].h[j],2e-9,"open valve steady head");
                near(s.state()[k].q_left[j],original[k].q_left[j],2e-11,"open valve signed flow");
            }
        }
        for(double sign:{-1.,1.}) {
            auto n=valve_case(sign);n.resistance_valves[0].conductance={{0,.2,.7,1},{1,1,0,0}};
            PrcSolver s(n);
            s.run([&](double t,const std::vector<PipeState>& pipes,const Diagnostics&) {
                const auto& v=s.resistance_valve_state().front();const double k=n.resistance_valves[0].conductance_at(t);
                near(v.flow,pipes[0].q_left.back(),2e-10,"closing valve upstream continuity");
                near(v.flow,pipes[1].q_right.front(),2e-10,"closing valve downstream continuity");
                if(k>0) near(v.upstream_head-v.downstream_head,5000*v.flow*std::abs(v.flow)/(k*k),2e-8,"signed valve loss during closure");
                else near(v.flow,0,2e-11,"fully closed valve exact flow");
            });
            check(s.prc_diagnostics().max_valve_head_residual<2e-8,"valve head residual diagnostic");
            check(s.prc_diagnostics().max_closed_valve_flow_residual<2e-11,"closed valve flow residual diagnostic");
        }
        // CFL=1 one-reach MOC gives an independent scalar quadratic oracle.
        {
            auto n=base();n.nodes={node(1,100,true),node(2,100)};n.pipes={pipe(1,1,2,100,.02)};
            n.pipes[0].reaches=1;n.nodes[1].elevation=20;n.nodes[1].demand=.02;
            n.nodes[1].pressure_dependent_demand=true;n.nodes[1].demand_coefficient=.02/std::sqrt(80.);
            n.nodes[1].demand_ramp={true,0,0,2};connect(n);PrcSolver s(n);
            const double B=s.state()[0].B,C=2*n.nodes[1].demand_coefficient,R=80+B*.02;
            const double y=2*R/(std::sqrt((B*C)*(B*C)+4*R)+B*C);
            s.step(.5);near(s.state()[0].h.back(),20+y*y,2e-9,"emitter head independent characteristic oracle");
            near(s.state()[0].q_left.back(),C*y,2e-11,"emitter flow independent characteristic oracle");
        }
        for(double z:{100.,110.}) {
            auto n=base();n.nodes={node(1,100,true),node(2,100)};n.pipes={pipe(1,1,2,100,0)};
            n.nodes[1].elevation=z;n.nodes[1].pressure_dependent_demand=true;n.nodes[1].demand_coefficient=.002;
            connect(n);PrcSolver s(n);s.run();near(s.state()[0].q_left.back(),0,1e-12,"dry/corner emitter remains zero");
        }
        // Device-only junction can participate without a fabricated pipe.
        {
            auto n=valve_case();n.nodes.push_back(node(5,95));n.resistance_valves[0].downstream_node=5;
            n.resistance_valves[0].resistance=2500;
            auto second=n.resistance_valves[0];second.id=72;second.upstream_node=5;second.downstream_node=3;
            n.resistance_valves.push_back(second);PrcSolver s(n);s.run();
            near(s.resistance_valve_state()[0].downstream_head,95,1e-8,"two valves device-only junction head");
            near(s.resistance_valve_state()[0].flow,s.resistance_valve_state()[1].flow,1e-11,"two valves device-only junction continuity");
        }
        {
            auto n=pump_case();n.nodes.front().fixed_head_tank=true;PrcSolver s(n);s.run();
            near(s.state().front().h.front(),100,1e-12,"declared frozen tank head remains fixed");
            check(std::any_of(s.network().warnings.begin(),s.network().warnings.end(),[](const auto& w){return w.find("tank head is frozen")!=std::string::npos;}),"frozen tank approximation warning");
        }
        // More than 129 endpoint unknowns exercises sparse assembly with one
        // changed branch; no full-grid dense reference is used by the solver.
        {
            auto n=base();n.nodes.push_back(node(1,100,true));
            for(int i=2;i<=130;++i) {
                auto v=node(i,100);v.demand=.001;v.pressure_dependent_demand=true;v.demand_coefficient=.0001;
                if(i==2) v.demand_ramp={true,0,.1,1.1};
                n.nodes.push_back(v);n.pipes.push_back(pipe(i,1,i,100,.001));
            }
            connect(n);PrcSolver s(n);s.run();check(s.prc_diagnostics().global_unknowns==130,"sparse large endpoint system size");
            check(s.diagnostics().max_junction_residual<2e-11,"sparse branched emitter balances");
        }
        {
            auto n=pump_case();n.nodes.back().pressure_dependent_demand=false;n.nodes.back().demand_coefficient=0;
            n.nodes.back().demand_ramp={true,0,0,1000};PrcSolver s(n);const auto before=s.state();const auto p=s.pump_state()[0];
            rejected([&]{s.step(100);},"pump domain violation is rejected");compare_state(s,before);
            near(s.diagnostics().time,0,0,"failed pump step time unchanged");
            near(s.pump_state()[0].flow,p.flow,0,"failed pump device state unchanged");
            near(s.prc_diagnostics().max_pump_head_residual,0,0,"failed pump diagnostics unchanged");
        }
        {
            auto n=valve_case();n.resistance_valves[0].conductance={{0,1},{1,1}};PrcSolver s(n);const auto before=s.state();
            rejected([&]{s.step(2);},"conductance extrapolation is rejected");compare_state(s,before);
            near(s.diagnostics().time,0,0,"failed valve step time unchanged");
        }
        rejected([]{auto n=pump_case();n.nodes.back().demand_coefficient*=1.01;PrcSolver s(n);},"inconsistent initial emitter rejected");
        rejected([]{auto n=pump_case();n.constant_speed_pumps[0].head_a0+=1;PrcSolver s(n);},"inconsistent initial pump rejected");
        rejected([]{auto n=pump_case();n.constant_speed_pumps[0].initial_flow=-.02;PrcSolver s(n);},"initial pump reverse flow rejected");
        rejected([]{auto n=valve_case();n.resistance_valves[0].resistance=-1;PrcSolver s(n);},"negative valve resistance rejected");
        rejected([]{auto n=valve_case();n.resistance_valves[0].conductance={{0,.5,.5,1},{1,1,0,0}};PrcSolver s(n);},"repeated valve times rejected");
        rejected([]{auto n=valve_case();n.resistance_valves[0].conductance={{0,.5},{1,0}};PrcSolver s(n);},"missing valve time coverage rejected");
        rejected([]{Solver s(pump_case());},"explicit solver cannot silently ignore pump/emitter edges");
        rejected([]{Solver s(valve_case());},"explicit solver cannot silently ignore valve edges");
        // Independent one-reach CFL=1 oracles for non-return closing and
        // reopening. An imposed initial pressure gradient is an incoming
        // wave, deliberately not a steady state or a fitted experiment.
        {
            auto n=pump_case();for(auto& p:n.pipes)p.reaches=1;
            auto& last=n.nodes.back();last.pressure_dependent_demand=false;last.demand_coefficient=0;
            last.initial_head=200;n.pipes.back().initial_head_end=200;n.constant_speed_pumps[0].non_return=true;
            PrcSolver s(n);const double B=s.state()[0].B,CP=100+B*.02,CM=200-B*.02;
            s.step(.5);const auto& p=s.pump_state()[0];
            check(p.non_return_closed,"incoming pressure wave closes non-return pump");
            near(p.flow,0,2e-12,"closed pump zero-flow complementarity branch");
            near(p.upstream_head,CP,2e-9,"closed pump upstream independent characteristic");
            near(p.downstream_head,CM,2e-9,"closed pump downstream independent characteristic");
            check(p.downstream_head-p.upstream_head-40>10,"closed pump permits positive head slack");
            check(s.prc_diagnostics().max_pump_head_residual<1e-8,"closed head slack is not counted as a head residual");
            check(s.prc_diagnostics().max_closed_pump_flow_residual<2e-12,"closed pump flow diagnostic");
        }
        {
            auto n=pump_case();for(auto& p:n.pipes) {p.reaches=1;p.initial_flow=0;}
            n.nodes[0].reservoir_head=n.nodes[0].initial_head=200;
            n.pipes[0].initial_head_start=200;
            n.nodes[2].initial_head=150;n.nodes[3].initial_head=150;
            n.pipes[1].initial_head_start=n.pipes[1].initial_head_end=150;
            n.nodes[3].pressure_dependent_demand=false;n.nodes[3].demand_coefficient=0;n.nodes[3].demand=0;
            n.constant_speed_pumps[0].initial_flow=0;n.constant_speed_pumps[0].non_return=true;
            PrcSolver s(n);check(s.pump_state()[0].non_return_closed,"initial closed pump accepts positive head slack");
            const double B=2*s.state()[0].B,A=10000,C=150-200-40;
            const double q=-2*C/(B+std::sqrt(B*B-4*A*C));
            s.step(.5);const auto& p=s.pump_state()[0];
            check(!p.non_return_closed,"incoming source wave reopens non-return pump");
            near(p.flow,q,2e-11,"reopened pump independent quadratic characteristic solution");
            near(p.upstream_head,200-.5*B*q,2e-9,"reopened upstream characteristic");
            near(p.downstream_head,150+.5*B*q,2e-9,"reopened downstream characteristic");
            near(p.downstream_head-p.upstream_head,40-10000*q*q,2e-9,"reopened pump resumes head curve equality");
        }
        // The original numerical benchmark extrapolates its polynomial to
        // negative gain at high forward flow. This must be a separate opt-in
        // from non-return behavior and must not relax the curve equation.
        for(bool non_return:{false,true}) {
            auto n=pump_case();for(auto& p:n.pipes)p.reaches=1;
            n.nodes[0].initial_head=n.nodes[0].reservoir_head=1000;n.pipes[0].initial_head_start=1000;
            n.constant_speed_pumps[0].non_return=non_return;
            PrcSolver guarded(n);const auto before=guarded.state();
            rejected([&]{guarded.step(.5);},"negative-head extrapolation remains disabled by default");
            compare_state(guarded,before);near(guarded.diagnostics().time,0,0,"negative-head rejection preserves time");
            n.constant_speed_pumps[0].allow_negative_head_extrapolation=true;PrcSolver s(n);
            const double B=s.state()[0].B,CP=1000+B*.02,CM=136-B*.02;
            const double A=10000,b=2*B,c=CM-CP-40,q=-2*c/(b+std::sqrt(b*b-4*A*c));
            s.step(.5);const auto& p=s.pump_state()[0];
            check(!p.non_return_closed,"negative-gain forward pump remains on open branch");
            check(p.downstream_head-p.upstream_head<0,"opt-in high-flow quadratic predicts negative gain");
            near(p.flow,q,2e-11,"negative-gain flow matches independent characteristic quadratic");
            near(p.upstream_head,CP-B*q,2e-9,"negative-gain upstream characteristic");
            near(p.downstream_head,CM+B*q,2e-9,"negative-gain downstream characteristic");
            near(p.downstream_head-p.upstream_head,40-10000*q*q,2e-8,"negative-gain curve equality remains strict");
            check(std::any_of(s.network().warnings.begin(),s.network().warnings.end(),[](const auto& w){return w.find("negative-head quadratic extrapolation")!=std::string::npos;}),"negative-gain extrapolation warning");
        }
        // Preserve a source steady solver's documented small mass residual.
        // The tolerance applies only on import; the transient solve still
        // enforces its original, much tighter independent continuity check.
        {
            auto n=pump_case();constexpr double source_residual=5e-8;
            n.nodes.back().demand+=source_residual;
            n.nodes.back().demand_coefficient=n.nodes.back().demand/std::sqrt(n.nodes.back().initial_head);
            rejected([&]{PrcSolver s(n);},"default initial continuity rejects source imbalance");
            n.options.initial_continuity_tolerance=1.01*source_residual;
            PrcSolver s(n);
            near(s.state().back().q_left.back(),.02,0,"source flow not adjusted by initial tolerance");
            near(s.state().back().h.back(),136,0,"source head not adjusted by initial tolerance");
            s.step(.05);
            check(s.diagnostics().max_junction_residual<1e-11+1e-9*.03,"initial allowance does not loosen transient mass tolerance");
            check(std::abs(s.state().back().q_left.back()-.02)>1e-10,"source imbalance causes measured initial adjustment after first step");
        }
        rejected([]{auto n=pump_case();n.options.initial_continuity_tolerance=-1;PrcSolver s(n);},"invalid initial continuity allowance rejected");
        std::cout<<checks<<" PRC network-device checks passed\n";
    } catch(const std::exception& e) {std::cerr<<"FAIL after "<<checks<<" checks: "<<e.what()<<'\n';return 1;}
}
