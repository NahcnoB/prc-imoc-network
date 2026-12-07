#include "v50/moc_network.hpp"
#include "v50/prc.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
int checks=0;
void check(bool ok,const std::string& message) {
    ++checks;if(!ok) throw std::runtime_error(message);
}
void near(double a,double b,double tol,const std::string& message) {
    check(std::isfinite(a)&&std::abs(a-b)<=tol,message+": "+std::to_string(a)+" vs "+std::to_string(b));
}
template<class F> void rejected(F f,const std::string& message) {
    bool threw=false;try{f();}catch(const std::exception&){threw=true;}check(threw,message);
}
void connect(v50::Network& n) {
    for(auto& x:n.nodes){x.starts.clear();x.ends.clear();}
    for(const auto& p:n.pipes)for(auto& x:n.nodes){
        if(x.id==p.start_node)x.starts.push_back(p.id);
        if(x.id==p.end_node)x.ends.push_back(p.id);
    }
}
v50::Network base() {
    v50::Network n;n.options.cavitation=v50::Cavitation::None;n.options.friction=v50::Friction::Fixed;
    n.options.dt=.05;n.options.duration=1;return n;
}
v50::Node node(int id,double head,bool fixed=false) {
    v50::Node n;n.id=id;n.initial_head=head;n.reservoir_head=head;
    if(fixed)n.kind=v50::NodeKind::Reservoir;return n;
}
v50::Pipe pipe(int id,int up,int down,double hu,double hd,double q,int reaches=2) {
    v50::Pipe p;p.id=id;p.start_node=up;p.end_node=down;p.length=100;p.diameter=.2;p.wave_speed=200;
    p.initial_head_start=hu;p.initial_head_end=hd;p.initial_flow=q;p.reaches=reaches;p.friction_flag=0;return p;
}
v50::Network ring(int count,int mode) {
    auto n=base();n.options.dt=0; // constructor chooses the physical stable step
    for(int i=0;i<count;++i)n.nodes.push_back(node(i+1,100+std::cos(2*v50::pi*mode*i/count)));
    for(int i=0;i<count;++i){
        auto p=pipe(i+1,i+1,(i+1)%count+1,n.nodes[i].initial_head,n.nodes[(i+1)%count].initial_head,0,1);
        p.length=1000./count;p.wave_speed=1000;n.pipes.push_back(p);
    }
    connect(n);return n;
}
v50::Network pump_case(bool device_only_source=false) {
    auto n=base();const double q=.02;
    n.nodes={node(1,100,true),node(2,100),node(3,136),node(4,136)};
    n.pipes={pipe(1,1,2,100,100,q),pipe(2,3,4,136,136,q)};
    v50::ConstantSpeedPump p;p.id=61;p.upstream_node=2;p.downstream_node=3;
    p.head_a0=40;p.head_a2=-10000;p.initial_flow=q;
    if(device_only_source){n.nodes.erase(n.nodes.begin()+1);n.pipes.erase(n.pipes.begin());p.upstream_node=1;}
    n.constant_speed_pumps={p};auto& end=n.nodes.back();end.demand=q;end.pressure_dependent_demand=true;
    end.demand_coefficient=q/std::sqrt(136.);connect(n);return n;
}
v50::Network valve_case(double sign=1) {
    auto n=base();const double q=sign*std::sqrt(10./5000),hu=sign>0?100:90,hd=sign>0?90:100;
    n.nodes={node(1,hu,true),node(2,hu),node(3,hd),node(4,hd,true)};
    n.pipes={pipe(1,1,2,hu,hu,q),pipe(2,3,4,hd,hd,q)};
    v50::ResistanceValve v;v.id=71;v.upstream_node=2;v.downstream_node=3;v.resistance=5000;v.initial_flow=q;
    n.resistance_valves={v};connect(n);return n;
}
void same_state(const std::vector<v50::PipeState>& a,const std::vector<v50::PipeState>& b,
                double ht,double qt,const std::string& message) {
    check(a.size()==b.size(),message+" pipe count");
    for(std::size_t k=0;k<a.size();++k){
        check(a[k].h.size()==b[k].h.size(),message+" point count");
        for(std::size_t j=0;j<a[k].h.size();++j){
            near(a[k].h[j],b[k].h[j],ht,message+" head");
            near(a[k].q_left[j],b[k].q_left[j],qt,message+" left flow");
            near(a[k].q_right[j],b[k].q_right[j],qt,message+" right flow");
        }
    }
}
}

int main() {
    using namespace v50;
    try {
        // Independent exact oracle for spatially interpolated characteristics.
        // Fractional CFL has amplification 1-alpha+alpha*exp(-i theta), NOT
        // the PRC all-CFL rational amplification. This also tests an even loop.
        for(int mode:{1,5})for(double alpha:{.25,.5,1.}) {
            constexpr int count=24;auto n=ring(count,mode);MocNetworkSolver s(n);
            const double dt=alpha/count,theta=2*pi*mode/count,B=s.state()[0].B;
            const auto amp=1.-alpha+alpha*std::exp(std::complex<double>(0,-theta));
            for(int step=1;step<=5;++step){
                s.step(dt);const auto exact=std::pow(amp,step);
                for(int i=0;i<count;++i){
                    const double phase=theta*i;
                    near(s.state()[i].h.front(),100+exact.real()*std::cos(phase),3e-9,"fractional-CFL characteristic head");
                    near(s.state()[i].q_right.front(),-exact.imag()*std::sin(phase)/B,3e-11,"fractional-CFL characteristic flow");
                    const int prev=(i+count-1)%count;
                    near(s.state()[prev].q_left.back(),s.state()[i].q_right.front(),3e-11,"loop point continuity");
                }
            }
        }
        // Freeze the fractional-foot source convention explicitly: interpolate
        // H and Q first, then evaluate S(Qfoot), rather than interpolating S.
        // The signed scalar root below is independent of the Newton port solve.
        {
            constexpr int count=12;constexpr double alpha=.4;auto n=ring(count,2);
            for(auto& p:n.pipes){p.friction_flag=.04;p.initial_flow=.003;}
            MocNetworkSolver s(n);const double dt=alpha/count,B=s.state()[0].B,Y=1/B;
            const double gamma=.04/(2*n.pipes[0].diameter*s.state()[0].area),c=.5*dt*gamma;
            for(int step=0;step<5;++step){
                const auto old=s.state();std::vector<double> hh(count),qq(count);
                for(int i=0;i<count;++i){
                    const int prev=(i+count-1)%count,next=(i+1)%count;
                    const double hi=old[i].h.front(),qi=old[i].q_right.front();
                    const double ha=(1-alpha)*hi+alpha*old[prev].h.front();
                    const double hb=(1-alpha)*hi+alpha*old[next].h.front();
                    const double qa=(1-alpha)*qi+alpha*old[prev].q_right.front();
                    const double qb=(1-alpha)*qi+alpha*old[next].q_right.front();
                    const double cp=qa+Y*ha-c*qa*std::abs(qa),cm=qb-Y*hb-c*qb*std::abs(qb);
                    hh[i]=(cp-cm)/(2*Y);const double r=.5*(cp+cm);
                    qq[i]=2*r/(1+std::sqrt(1+4*c*std::abs(r)));
                }
                s.step(dt);
                for(int i=0;i<count;++i){
                    near(s.state()[i].h.front(),hh[i],4e-9,"Darcy source evaluated at interpolated characteristic foot");
                    near(s.state()[i].q_right.front(),qq[i],4e-11,"trapezoidal current-point Darcy root");
                }
            }
        }
        // First arrival at a nonuniform three-port junction: characteristic
        // feet are alpha_e of the way from the node to each old outer point.
        // All old Q=0. The analytic pressure is weighted by physical Y=1/B.
        for(bool fractional:{false,true}) {
            auto n=base();n.nodes.push_back(node(1,100));
            const double incident[3]={1.,-.25,.4};const double diam[3]={.2,.3,.15};
            for(int e=0;e<3;++e){
                const double far=100+2*incident[e];n.nodes.push_back(node(e+2,far,true));
                auto p=pipe(e+1,1,e+2,100,far,0,1);p.diameter=diam[e];
                if(fractional){p.wave_speed=200+100*e;p.length=100+30*e;}
                n.pipes.push_back(p);
            }
            connect(n);MocNetworkSolver s(n);const double dt=fractional?.2:.5;
            double numerator=0,denominator=0;
            for(int e=0;e<3;++e){const auto& p=s.state()[e];const double a=p.speed*dt/p.dx,Y=1/p.B;numerator+=Y*a*2*incident[e];denominator+=Y;}
            const double dh=numerator/denominator;s.step(dt);double balance=0;
            for(int e=0;e<3;++e){const auto& p=s.state()[e];const double a=p.speed*dt/p.dx;
                near(p.h.front(),100+dh,3e-9,"three-port characteristic scattering head");
                near(p.q_right.front(),(dh-a*2*incident[e])/p.B,3e-11,"three-port characteristic scattering flow");balance+=p.q_right.front();
            }
            near(balance,0,3e-11,"three-port total flux");
        }
        // At CFL one, old-foot/new-point trapezoidal Darcy source integration
        // is exactly the source quadrature used by original PRC. This is a
        // cross-check, in addition to the independent characteristic oracles.
        {
            auto n=base();const double q=.02,D=.2,A=pi*D*D/4,f=.025,L=100;
            const double loss=f*L*q*q/(2*n.options.gravity*D*A*A);
            n.nodes={node(1,100,true),node(2,100-loss)};n.nodes.back().demand=q;
            n.nodes.back().demand_ramp={true,0,.15,1.2};
            auto p=pipe(1,1,2,100,100-loss,q,8);p.friction_flag=f;n.pipes={p};connect(n);
            MocNetworkSolver moc(n);PrcSolver prc(n);const double dt=.0625;
            for(int k=0;k<8;++k){moc.step(dt);prc.step(dt);same_state(moc.state(),prc.state(),4e-8,4e-10,"CFL-one trapezoidal-source PRC equivalence");}
        }
        // Nonlinear device equations and PDD are checked from actual states,
        // rather than accepting the solver's residual diagnostics as an oracle.
        for(bool only_source:{false,true}) {
            auto n=pump_case(only_source);n.nodes.back().demand_ramp={true,0,.3,1.3};MocNetworkSolver s(n);
            s.run([&](double t,const std::vector<PipeState>& state,const Diagnostics&){
                const auto& p=s.pump_state().front();
                near(p.downstream_head-p.upstream_head,40-10000*p.flow*p.flow,3e-8,"MOC pump head curve");
                if(!only_source)near(state.front().q_left.back(),p.flow,3e-10,"MOC pump inlet flow");
                near(state.back().q_right.front(),p.flow,3e-10,"MOC pump outlet flow");
                near(state.back().q_left.back(),n.nodes.back().demand_at(t,state.back().h.back()),3e-10,"MOC PDD terminal flow");
            });
            check(std::abs(s.pump_state().front().flow-.02)>1e-5,"MOC pump transient response");
        }
        // Independent one-reach characteristic oracles for both sides of the
        // ideal non-return complementarity switch; these are incoming waves.
        {
            auto n=pump_case();for(auto& p:n.pipes)p.reaches=1;
            n.nodes.back().pressure_dependent_demand=false;n.nodes.back().demand_coefficient=0;
            n.nodes.back().initial_head=200;n.pipes.back().initial_head_end=200;n.constant_speed_pumps[0].non_return=true;
            MocNetworkSolver s(n);const double B=s.state()[0].B,cp=100+B*.02,cm=200-B*.02;
            s.step(.5);const auto& p=s.pump_state().front();
            check(p.non_return_closed,"MOC incoming wave closes non-return pump");
            near(p.flow,0,3e-11,"MOC non-return closed flow");
            near(p.upstream_head,cp,3e-9,"MOC closed upstream characteristic");
            near(p.downstream_head,cm,3e-9,"MOC closed downstream characteristic");
            check(p.downstream_head-p.upstream_head-40>10,"MOC closed pump permits positive slack");
        }
        {
            auto n=pump_case();for(auto& p:n.pipes){p.reaches=1;p.initial_flow=0;}
            n.nodes[0].initial_head=n.nodes[0].reservoir_head=200;n.pipes[0].initial_head_start=200;
            n.nodes[2].initial_head=n.nodes[3].initial_head=150;
            n.pipes[1].initial_head_start=n.pipes[1].initial_head_end=150;
            n.nodes.back().pressure_dependent_demand=false;n.nodes.back().demand_coefficient=0;n.nodes.back().demand=0;
            n.constant_speed_pumps[0].initial_flow=0;n.constant_speed_pumps[0].non_return=true;
            MocNetworkSolver s(n);const double B=s.state()[0].B;
            const double q=180/(2*B+std::sqrt(4*B*B+4*10000*90));
            s.step(.5);const auto& p=s.pump_state().front();
            check(!p.non_return_closed,"MOC incoming wave reopens pump");
            near(p.flow,q,3e-11,"MOC reopened pump independent quadratic");
            near(p.upstream_head,200-B*q,3e-9,"MOC reopened upstream characteristic");
            near(p.downstream_head,150+B*q,3e-9,"MOC reopened downstream characteristic");
        }
        for(double sign:{-1.,1.}) {
            auto n=valve_case(sign);n.resistance_valves[0].conductance={{0,.2,.7,1},{1,1,0,0}};MocNetworkSolver s(n);
            s.run([&](double t,const std::vector<PipeState>& state,const Diagnostics&){
                const auto& v=s.resistance_valve_state().front();const double k=n.resistance_valves[0].conductance_at(t);
                near(v.flow,state[0].q_left.back(),3e-10,"MOC signed valve inlet flow");
                near(v.flow,state[1].q_right.front(),3e-10,"MOC signed valve outlet flow");
                if(k>0)near(v.upstream_head-v.downstream_head,5000*v.flow*std::abs(v.flow)/(k*k),4e-8,"MOC signed valve loss");
                else near(v.flow,0,3e-11,"MOC exact valve shutoff");
            });
        }
        // A scalar emitter oracle solves y^2+B*C*y=Hfoot-z+B*Qfoot,
        // where y=sqrt(H-z). CFL one makes the foot the upstream reservoir.
        {
            auto n=base();n.nodes={node(1,100,true),node(2,100)};n.pipes={pipe(1,1,2,100,100,.02,1)};
            n.nodes[1].elevation=20;n.nodes[1].demand=.02;n.nodes[1].pressure_dependent_demand=true;
            n.nodes[1].demand_coefficient=.02/std::sqrt(80.);n.nodes[1].demand_ramp={true,0,0,2};connect(n);
            MocNetworkSolver s(n);const double B=s.state()[0].B,C=2*n.nodes[1].demand_coefficient,R=80+B*.02;
            const double y=2*R/(std::sqrt(B*B*C*C+4*R)+B*C);
            s.step(.5);near(s.state()[0].h.back(),20+y*y,3e-9,"independent MOC emitter head");
            near(s.state()[0].q_left.back(),C*y,3e-11,"independent MOC emitter flow");
        }
        // Reversing pipe orientation leaves every physical trajectory unchanged.
        {
            auto n=valve_case();n.resistance_valves[0].smooth_ramp={true,.1,.5,.6};
            auto rev=n;for(auto& p:rev.pipes){std::swap(p.start_node,p.end_node);std::swap(p.initial_head_start,p.initial_head_end);p.initial_flow=-p.initial_flow;}connect(rev);
            MocNetworkSolver a(n),b(rev);a.run();b.run();
            for(std::size_t k=0;k<a.state().size();++k)for(std::size_t j=0;j<a.state()[k].h.size();++j){const auto z=a.state()[k].h.size()-1-j;
                near(a.state()[k].h[j],b.state()[k].h[z],4e-8,"MOC orientation head");
                near(a.state()[k].q_left[j],-b.state()[k].q_right[z],4e-10,"MOC orientation flow");
            }
        }
        // Time-step rejection must happen before any physical state commits.
        {
            auto n=pump_case();MocNetworkSolver s(n);s.step(.05);const auto before=s.state();const auto t=s.diagnostics().time;
            const auto pump=s.pump_state().front();rejected([&]{s.step(.251);},"explicit MOC rejects CFL greater than one");
            same_state(s.state(),before,0,0,"CFL rejection atomic rollback");near(s.diagnostics().time,t,0,"CFL failure preserves time");
            near(s.pump_state().front().flow,pump.flow,0,"CFL failure preserves device flow");
            rejected([&]{s.step(0);},"zero step rejected");rejected([&]{s.step(-1);},"negative step rejected");
        }
        rejected([]{auto n=base();n=valve_case();n.options.cavitation=Cavitation::DVCM;MocNetworkSolver s(n);},"unimplemented cavitation rejected");
        rejected([]{auto n=pump_case();n.nodes.back().demand_coefficient*=1.01;MocNetworkSolver s(n);},"inconsistent PDD initial state rejected");
        rejected([]{auto n=valve_case();n.resistance_valves[0].resistance=-1;MocNetworkSolver s(n);},"negative valve resistance rejected");
        std::cout<<checks<<" explicit MOC network checks passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<"MOC network test failed: "<<e.what()<<'\n';return 1;}
}
