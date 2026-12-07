#include "v50/compact.hpp"
#include "v50/prc.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
int checks=0;
void check(bool ok,const std::string& message) {++checks;if(!ok)throw std::runtime_error(message);}
void near(double a,double b,double tol,const std::string& message) {
    check(std::isfinite(a)&&std::abs(a-b)<=tol,message+": "+std::to_string(a)+" vs "+std::to_string(b));
}
template<class F>void rejected(F f,const std::string& message) {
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
    n.options.dt=.04;n.options.duration=.8;return n;
}
v50::Node node(int id,double head,bool fixed=false) {
    v50::Node n;n.id=id;n.initial_head=head;n.reservoir_head=head;
    if(fixed)n.kind=v50::NodeKind::Reservoir;
    return n;
}
v50::Pipe pipe(int id,int up,int down,double hu,double hd,double q,int reaches=4) {
    v50::Pipe p;p.id=id;p.start_node=up;p.end_node=down;p.length=100;p.diameter=.2;p.wave_speed=200;
    p.initial_head_start=hu;p.initial_head_end=hd;p.initial_flow=q;p.reaches=reaches;p.friction_flag=0;return p;
}
v50::Network sine_ring(int count,int mode,bool anchored=true) {
    auto n=base();
    for(int i=0;i<count;++i)n.nodes.push_back(node(i+1,100+std::sin(2*v50::pi*mode*i/count),anchored&&i==0));
    for(int i=0;i<count;++i){
        auto p=pipe(i+1,i+1,(i+1)%count+1,n.nodes[i].initial_head,n.nodes[(i+1)%count].initial_head,0,1);
        p.length=1000./count;p.wave_speed=1000;n.pipes.push_back(p);
    }
    connect(n);return n;
}
v50::Network pump_case(bool source_only_device=false) {
    auto n=base();const double q=.02;
    n.nodes={node(1,100,true),node(2,100),node(3,136),node(4,136)};
    n.pipes={pipe(1,1,2,100,100,q),pipe(2,3,4,136,136,q)};
    v50::ConstantSpeedPump p;p.id=61;p.upstream_node=2;p.downstream_node=3;
    p.head_a0=40;p.head_a2=-10000;p.initial_flow=q;
    if(source_only_device){n.nodes.erase(n.nodes.begin()+1);n.pipes.erase(n.pipes.begin());p.upstream_node=1;}
    n.constant_speed_pumps={p};n.nodes.back().demand=q;n.nodes.back().pressure_dependent_demand=true;
    n.nodes.back().demand_coefficient=q/std::sqrt(136.);connect(n);return n;
}
v50::Network valve_case(double sign=1) {
    auto n=base();const double q=sign*std::sqrt(10./5000),hu=sign>0?100:90,hd=sign>0?90:100;
    n.nodes={node(1,hu,true),node(2,hu),node(3,hd),node(4,hd,true)};
    n.pipes={pipe(1,1,2,hu,hu,q),pipe(2,3,4,hd,hd,q)};
    v50::ResistanceValve v;v.id=71;v.upstream_node=2;v.downstream_node=3;v.resistance=5000;v.initial_flow=q;
    v.smooth_ramp={true,.1,.5,.6};n.resistance_valves={v};connect(n);return n;
}
void same_state(const std::vector<v50::PipeState>& a,const std::vector<v50::PipeState>& b,double ht,double qt,const std::string& label) {
    check(a.size()==b.size(),label+" pipe count");
    for(std::size_t k=0;k<a.size();++k){
        check(a[k].h.size()==b[k].h.size(),label+" point count");
        for(std::size_t j=0;j<a[k].h.size();++j){
            near(a[k].h[j],b[k].h[j],ht,label+" head");
            near(a[k].q_left[j],b[k].q_left[j],qt,label+" left flow");
            near(a[k].q_right[j],b[k].q_right[j],qt,label+" right flow");
        }
    }
}
double storage(const std::vector<v50::PipeState>& p,double g) {
    double v=0;
    for(const auto& s:p)for(std::size_t j=0;j+1<s.h.size();++j) {
        v+=g*s.area*s.dx/(s.speed*s.speed)*.5*(s.h[j]+s.h[j+1]);
    }
    return v;
}
double compact_energy(const std::vector<v50::PipeState>& p,double g) {
    double e=0;for(const auto& s:p)for(std::size_t j=0;j+1<s.h.size();++j){
        const double h=.5*(s.h[j]+s.h[j+1])-100,q=.5*(s.q_right[j]+s.q_left[j+1]);
        e+=.5*s.dx*(g*s.area*h*h/(s.speed*s.speed)+q*q/(g*s.area));
    }
    return e;
}
void same_devices(const std::vector<v50::CompactDeviceState>& a,
                  const std::vector<v50::CompactDeviceState>& b,const std::string& label) {
    check(a.size()==b.size(),label+" device count");
    for(std::size_t i=0;i<a.size();++i) {
        check(a[i].id==b[i].id,label+" device id");
        near(a[i].upstream_head,b[i].upstream_head,1e-8,label+" upstream head");
        near(a[i].downstream_head,b[i].downstream_head,1e-8,label+" downstream head");
        near(a[i].flow,b[i].flow,2e-11,label+" device flow");
        near(a[i].conductance,b[i].conductance,0,label+" conductance");
        check(a[i].non_return_closed==b[i].non_return_closed,label+" non-return branch");
    }
}
// Full sparse Newton remains an independent linear-algebra control for the
// exact Schur elimination. Both must satisfy the unchanged nonlinear system,
// hidden constraints, endpoint device laws and physical storage balance.
void compare_stage_solvers(const v50::Network& n,v50::CompactMethod method,
                           const std::vector<double>& steps,const std::string& label) {
    using namespace v50;
    CompactSolver full(n,method,CompactStageSolve::Full),condensed(n,method,CompactStageSolve::Condensed);
    const std::size_t stages=method==CompactMethod::GaussLegendre4?2:1;
    std::size_t expected_global=n.constant_speed_pumps.size()+n.resistance_valves.size(),max_local=0;
    for(const auto& x:n.nodes)if(x.kind!=NodeKind::Reservoir)++expected_global;
    expected_global*=stages;
    for(const auto& p:condensed.state())max_local=std::max(max_local,2*stages*(p.h.size()-1));
    check(full.stage_solve()==CompactStageSolve::Full&&condensed.stage_solve()==CompactStageSolve::Condensed,label+" selected linear algebra paths");
    check(condensed.compact_diagnostics().global_stage_unknowns==expected_global,label+" Schur keeps only node heads and device flows");
    check(condensed.compact_diagnostics().max_pipe_stage_unknowns==max_local,label+" Schur eliminates both endpoint flows");
    check(full.compact_diagnostics().global_stage_unknowns==full.compact_diagnostics().stage_unknowns,label+" full control keeps original stage system");
    same_state(full.state(),condensed.state(),0,0,label+" initial projection");
    for(double dt:steps) {
        const double before_full=storage(full.state(),n.options.gravity),before_condensed=storage(condensed.state(),n.options.gravity);
        for(auto* solver:{&full,&condensed}) {
            try {solver->step(dt);}
            catch(const std::exception& e) {
                std::ostringstream message;message<<label<<", "<<(method==CompactMethod::Trapezoidal?"CN":"GL2")
                    <<", "<<(solver==&full?"full":"condensed")<<", time="<<solver->diagnostics().time<<", dt="<<dt<<": "<<e.what();
                throw std::runtime_error(message.str());
            }
        }
        same_state(full.state(),condensed.state(),1e-8,2e-11,label+" full versus condensed");
        check(full.node_heads().size()==condensed.node_heads().size(),label+" node count");
        for(std::size_t i=0;i<full.node_heads().size();++i)
            near(full.node_heads()[i],condensed.node_heads()[i],1e-8,label+" node head");
        same_devices(full.pump_state(),condensed.pump_state(),label+" pump");
        same_devices(full.resistance_valve_state(),condensed.resistance_valve_state(),label+" valve");
        const auto& condensed_diagnostics=condensed.compact_diagnostics();
        check(condensed_diagnostics.local_factorizations==n.pipes.size()*static_cast<std::size_t>(condensed_diagnostics.last_newton_iterations),label+" actual per-pipe LU usage");
        check(condensed_diagnostics.global_factorizations==(expected_global?static_cast<std::size_t>(condensed_diagnostics.last_newton_iterations):0),label+" global LU handles empty Schur system");
        check(full.compact_diagnostics().local_factorizations==0,label+" full control has no local LU");
        for(const auto* solver:{&full,&condensed}) {
            const auto& d=solver->compact_diagnostics();
            check(d.max_stage_scaled_residual<=2.01e-11,label+" original nonlinear stage residual");
            check(d.max_endpoint_scaled_residual<=2.01e-11,label+" original endpoint residual");
            check(d.max_hidden_scaled_residual<=3e-11,label+" hidden constraint residual");
            check(d.max_linear_scaled_residual<=1e-9,label+" recovered original Jacobian residual");
            check(solver->diagnostics().max_junction_residual<=1e-10,label+" physical junction residual");
            const double before=solver==&full?before_full:before_condensed;
            const double delta=storage(solver->state(),n.options.gravity)-before;
            near(delta,d.physical_storage_change,5e-12,label+" independently summed physical storage");
            near(delta,d.integrated_external_inflow,5e-11,label+" stage flux conservation");
            const double t=solver->diagnostics().time;
            for(std::size_t i=0;i<n.resistance_valves.size();++i) {
                const auto& law=n.resistance_valves[i];const auto& state=solver->resistance_valve_state()[i];
                const double k=law.conductance_at(t);
                if(k==0) near(state.flow,0,2e-11,label+" exactly closed valve");
                else near(state.upstream_head-state.downstream_head,law.resistance*state.flow*std::abs(state.flow)/(k*k),3e-8,label+" independently evaluated physical valve head law");
            }
            for(std::size_t i=0;i<n.constant_speed_pumps.size();++i) {
                const auto& law=n.constant_speed_pumps[i];const auto& state=solver->pump_state()[i];
                const double slack=state.downstream_head-state.upstream_head-law.head_a0-state.flow*(law.head_a1+law.head_a2*state.flow);
                if(state.non_return_closed) {
                    near(state.flow,0,2e-11,label+" closed pump zero flow");
                    check(slack>=-3e-8,label+" closed pump admissible slack");
                } else near(slack,0,3e-8,label+" independently evaluated pump law");
            }
        }
    }
}
}

int main() {
    using namespace v50;
    try {
        // Independent original-grid Fourier oracle. tan(theta/2), not the
        // staggered sin(theta/2), is the preserved compact spatial symbol.
        // Anchoring a zero of the sine wave retains its periodic exact mode.
        for(auto method:{CompactMethod::Trapezoidal,CompactMethod::GaussLegendre4})
        for(int count:{11,12})for(int mode:{1,4})for(double cfl:{.4,3.}) {
            auto n=sine_ring(count,mode);CompactSolver s(n,method);
            const double dt=cfl/count,theta=2*pi*mode/count,omega=2*count*std::tan(theta/2);
            const double Y=1/s.state()[0].B,initial_energy=compact_energy(s.state(),n.options.gravity);
            const std::complex<double> z(0,omega*dt);
            const auto amp=method==CompactMethod::Trapezoidal?(1.+z/2.)/(1.-z/2.):(1.+z/2.+z*z/12.)/(1.-z/2.+z*z/12.);
            for(int step=1;step<=4;++step){
                s.step(dt);const auto exact=std::pow(amp,step);
                for(int i=0;i<count;++i){
                    near(s.state()[i].h.front(),100+std::sin(theta*i)*exact.real(),5e-8,"original compact Fourier head");
                    near(s.state()[i].q_right.front(),-Y*std::cos(theta*i)*exact.imag(),5e-11,"original compact Fourier flow");
                    near(s.state()[(i+count-1)%count].q_left.back(),s.state()[i].q_right.front(),5e-11,"compact cycle port continuity");
                }
                near(compact_energy(s.state(),n.options.gravity)/initial_energy,1,1e-7,"compact quadratic energy");
            }
        }
        // Original characteristics and common-source trapezoidal are exactly
        // equivalent when friction vanishes, including an even network loop.
        for(int count:{11,12})for(double cfl:{.3,1.,4.}) {
            auto n=sine_ring(count,2);PrcSolver old(n);CompactSolver candidate(n,CompactMethod::Trapezoidal);
            for(int k=0;k<5;++k){old.step(cfl/count);candidate.step(cfl/count);
                same_state(old.state(),candidate.state(),8e-8,8e-11,"frictionless original PRC equivalence");}
        }
        // Heterogeneous branch with unequal cell CFL, direct point-port
        // continuity, and time-dependent prescribed withdrawal.
        {
            auto n=base();n.nodes={node(1,100,true),node(2,100),node(3,100),node(4,100)};
            n.pipes={pipe(1,1,2,100,100,.04,3),pipe(2,2,3,100,100,.02,4),pipe(3,2,4,100,100,.02,5)};
            n.pipes[1].length=130;n.pipes[2].length=90;n.pipes[2].diameter=.16;n.pipes[2].wave_speed=270;
            n.nodes[2].demand=n.nodes[3].demand=.02;n.nodes[2].demand_ramp={true,0,.4,1.2};connect(n);
            PrcSolver old(n);CompactSolver s(n,CompactMethod::Trapezoidal);
            for(int k=0;k<6;++k){old.step(.06);s.step(.06);same_state(old.state(),s.state(),8e-8,8e-11,"heterogeneous branch PRC equivalence");
                const auto& p=s.state();near(p[0].q_left.back(),p[1].q_right.front()+p[2].q_right.front(),5e-11,"branch original port balance");}
        }
        // Exact nonlinear fixed-Darcy solution with constant pressure gradient:
        // H stays linear, all point flows obey Q'=F−gamma Q^2, and
        // Q=Qs*tanh(gamma*Qs*t+atanh(Q0/Qs)). Positive Q avoids reversal.
        // The unforced decay Q'=−gamma Q^2 is unsuitable as a generic order
        // oracle: GL2 has sixth-order superconvergence on that special case.
        for(auto method:{CompactMethod::Trapezoidal,CompactMethod::GaussLegendre4}) {
            double prev=0;
            for(double dt:{.16,.08,.04}) {
                auto n=base();const double q0=.1,qs=.2,f=.2;n.options.dt=dt;n.options.duration=.64;
                auto p=pipe(1,1,2,400,400,q0,4);p.friction_flag=f;
                const double gamma=f/(2*p.diameter*p.area()),forcing=gamma*qs*qs;
                p.initial_head_end=400-forcing*p.length/(n.options.gravity*p.area());
                n.nodes={node(1,400,true),node(2,p.initial_head_end,true)};n.pipes={p};connect(n);
                CompactSolver s(n,method);s.run();
                const double exact=qs*std::tanh(gamma*qs*n.options.duration+std::atanh(q0/qs));
                const double err=std::abs(s.state()[0].q_right.front()-exact);
                check(err>1e-13,"Darcy temporal error above roundoff");
                if(prev){const double ratio=prev/err;std::ostringstream msg;
                    msg<<"same-space nonlinear Darcy temporal order: method="<<(method==CompactMethod::Trapezoidal?"CN":"GL2")
                       <<" dt="<<dt<<" previous_error="<<std::scientific<<prev<<" error="<<err<<" ratio="<<ratio;
                    check(method==CompactMethod::Trapezoidal?(ratio>3.4&&ratio<4.7):(ratio>11&&ratio<20),msg.str());}
                prev=err;
                for(const auto& st:s.state())for(std::size_t j=0;j<st.h.size();++j){
                    const double expected_h=400+(p.initial_head_end-400)*j/(st.h.size()-1);
                    near(st.h[j],expected_h,5e-8,"exact linear Darcy compact pressure");
                    near(st.q_left[j],s.state()[0].q_right.front(),5e-11,"uniform Darcy point flows");
                    check(st.q_left[j]>0,"Darcy test remains on smooth positive branch");
                }
            }
        }
        // Exercise the unanchored odd-cycle head pivot separately. This decay
        // has a special GL2 error cancellation, so it is an accuracy oracle,
        // not the generic time-order test above.
        {
            auto n=sine_ring(7,1,false);n.options.dt=.08;n.options.duration=.64;
            for(auto& x:n.nodes)x.initial_head=x.reservoir_head=100;
            for(auto& p:n.pipes){p.initial_head_start=p.initial_head_end=100;p.initial_flow=.1;p.friction_flag=.2;}
            CompactSolver s(n);s.run();const double gamma=.2/(2*n.pipes[0].diameter*n.pipes[0].area());
            const double exact=.1/(1+gamma*.1*n.options.duration);
            for(const auto& p:s.state())for(std::size_t j=0;j<p.h.size();++j){
                near(p.h[j],100,5e-8,"unanchored odd-cycle head pivot");
                near(p.q_left[j],exact,1e-9,"unanchored odd-cycle Darcy decay");
            }
        }
        // Initial source continuity residual is explicitly permitted by the
        // importer tolerance. Consistency projection must be visible and must
        // preserve every original H and every cell average Q.
        {
            auto n=base();n.options.initial_continuity_tolerance=2e-5;
            n.nodes={node(1,100,true),node(2,100),node(3,100,true)};
            n.pipes={pipe(1,1,2,100,100,.02,2),pipe(2,2,3,100,100,.02001,4)};connect(n);
            PrcSolver raw(n);const auto before=raw.state();CompactSolver s(n);
            double maxq=0,maxh=0;
            for(std::size_t k=0;k<before.size();++k)for(std::size_t j=0;j<before[k].h.size();++j){
                maxh=std::max(maxh,std::abs(s.state()[k].h[j]-before[k].h[j]));
                maxq=std::max(maxq,std::abs(s.state()[k].q_left[j]-before[k].q_left[j]));
                near(s.state()[k].h[j],before[k].h[j],2e-10,"anchored initial projection preserves H");
                if(j+1<before[k].h.size())near(.5*(s.state()[k].q_right[j]+s.state()[k].q_left[j+1]),.5*(before[k].q_right[j]+before[k].q_left[j+1]),2e-12,"initial projection preserves cell Q average");
            }
            check(maxq>1e-7,"nontrivial initial consistency projection detected");
            near(s.compact_diagnostics().initial_projection_max_flow_change,maxq,2e-12,"initial flow correction diagnostic");
            near(s.compact_diagnostics().initial_projection_max_head_change,maxh,2e-10,"initial head correction diagnostic");
            near(s.state()[0].q_left.back(),s.state()[1].q_right.front(),2e-11,"projected initial node balance");
        }
        // Nonlinear endpoint device laws are checked directly, independently
        // of the solver's stage/endpoint residual diagnostics.
        for(auto method:{CompactMethod::Trapezoidal,CompactMethod::GaussLegendre4}) {
            for(double sign:{-1.,1.}) {
                auto n=valve_case(sign);CompactSolver s(n,method);double oldV=storage(s.state(),n.options.gravity),cumulative=0;
                s.run([&](double t,const auto& state,const auto& d){
                    const auto& v=s.resistance_valve_state().front();const double k=n.resistance_valves[0].conductance_at(t);
                    near(v.upstream_head-v.downstream_head,5000*v.flow*std::abs(v.flow)/(k*k),3e-7,"compact endpoint nonlinear valve law");
                    near(state[0].q_left.back(),v.flow,5e-10,"compact valve inlet point flow");
                    near(state[1].q_right.front(),v.flow,5e-10,"compact valve outlet point flow");
                    const double V=storage(state,n.options.gravity);
                    if(d.steps){
                        const auto& c=s.compact_diagnostics();near(c.physical_storage_change,V-oldV,5e-12,"independently summed compact physical storage");
                        near(V-oldV,c.integrated_external_inflow,5e-11,"stage flux physical storage balance");
                        cumulative+=V-oldV-c.integrated_external_inflow;
                    }oldV=V;
                });near(cumulative,0,3e-10,"cumulative compact physical storage");
            }
            for(bool only_device:{false,true}) {
                auto n=pump_case(only_device);n.nodes.back().demand_ramp={true,0,.4,1.2};CompactSolver s(n,method);
                s.run([&](double t,const auto& state,const auto&){
                    const auto& p=s.pump_state().front();near(p.downstream_head-p.upstream_head,40-10000*p.flow*p.flow,3e-7,"compact endpoint pump curve");
                    if(!only_device)near(state.front().q_left.back(),p.flow,5e-10,"compact pump inlet point flow");
                    near(state.back().q_right.front(),p.flow,5e-10,"compact pump outlet point flow");
                    near(state.back().q_left.back(),n.nodes.back().demand_at(t,state.back().h.back()),5e-10,"compact endpoint PDD law");
                });check(std::abs(s.pump_state().front().flow-.02)>1e-6,"compact pump network responds to demand");
            }
        }
        // Orientation independence also tests signs of hidden endpoint rows.
        {
            auto n=valve_case(),r=n;for(auto& p:r.pipes){std::swap(p.start_node,p.end_node);std::swap(p.initial_head_start,p.initial_head_end);p.initial_flow=-p.initial_flow;}connect(r);
            CompactSolver a(n),b(r);a.run();b.run();
            for(std::size_t k=0;k<a.state().size();++k)for(std::size_t j=0;j<a.state()[k].h.size();++j){const auto z=a.state()[k].h.size()-1-j;
                near(a.state()[k].h[j],b.state()[k].h[z],8e-8,"compact orientation head");
                near(a.state()[k].q_left[j],-b.state()[k].q_right[z],8e-10,"compact orientation flow");}
        }
        // Current index-one reduction must reject an undetermined alternating
        // head mode instead of accepting a zero residual or regularizing it.
        rejected([]{CompactSolver s(sine_ring(12,1,false));},"singular unanchored even cycle rejected");
        // A boundary event after a valid step drives a single-phase candidate
        // below vapor head. This exercises rollback after stage work, not
        // only input validation. Absolute withdrawal remains prescribed.
        for(auto method:{CompactMethod::Trapezoidal,CompactMethod::GaussLegendre4}) {
            auto n=base();n.nodes={node(1,100,true),node(2,100)};
            n.nodes[1].demand=.01;n.nodes[1].demand_ramp={true,.05,0,1000};
            n.pipes={pipe(1,1,2,100,100,.01,1)};connect(n);
            CompactSolver s(n,method);s.step(.04);const auto before=s.state();
            const double time=s.diagnostics().time;const auto steps=s.diagnostics().steps;
            const auto heads=s.node_heads();
            rejected([&]{s.step(.2);},"sub-vapor boundary step rejected after stage solve");
            same_state(s.state(),before,0,0,"failed physical step restores original compact state");
            near(s.diagnostics().time,time,0,"failed physical step preserves time");
            check(s.diagnostics().steps==steps,"failed physical step preserves step count");
            check(s.node_heads()==heads,"failed physical step preserves node heads");
        }
        {
            auto n=valve_case();CompactSolver s(n);s.step(.04);const auto before=s.state();const double time=s.diagnostics().time;
            rejected([&]{s.step(0);},"zero compact step rejected");rejected([&]{s.step(-.01);},"negative compact step rejected");
            same_state(s.state(),before,0,0,"invalid compact step atomic rollback");near(s.diagnostics().time,time,0,"invalid step preserves compact time");
        }
        // Condense the entire Dirichlet pipe block, including BOTH endpoint
        // flows. One-sided cell marching would be singular at CN CFL=1.
        // Two reservoirs also exercise an empty global Schur system.
        for(auto method:{CompactMethod::Trapezoidal,CompactMethod::GaussLegendre4})
        for(int reaches:{1,2,3,7})for(double cfl:{.2,1.,8.}) {
            auto n=base();n.nodes={node(1,100,true),node(2,98,true)};
            n.pipes={pipe(1,1,2,100,98,.012,reaches)};n.pipes[0].friction_flag=.025;connect(n);
            const double dt=cfl*n.pipes[0].length/(n.pipes[0].wave_speed*reaches);
            compare_stage_solvers(n,method,{dt,dt,.7*dt},"Dirichlet pipe Schur, reaches="+std::to_string(reaches)+", CFL="+std::to_string(cfl));
        }
        // Loops contain odd and even cell paths, heterogeneous pipe blocks,
        // and reversed pipe orientations. A consistent unanchored odd loop
        // is included; its head pivot belongs to endpoint recovery, not LU.
        for(auto method:{CompactMethod::Trapezoidal,CompactMethod::GaussLegendre4}) {
            for(int count:{7,8})for(bool reverse:{false,true}) {
                auto n=sine_ring(count,2);
                for(std::size_t i=0;i<n.pipes.size();++i) {
                    auto& p=n.pipes[i];p.reaches=1+static_cast<int>(i%3);p.wave_speed=600+70*i;p.diameter=.16+.01*(i%4);p.friction_flag=.018;
                    if(reverse&&i%2) {std::swap(p.start_node,p.end_node);std::swap(p.initial_head_start,p.initial_head_end);p.initial_flow=-p.initial_flow;}
                }
                connect(n);compare_stage_solvers(n,method,{.04,.04,.09,.13},"heterogeneous oriented loop Schur");
            }
            auto ring=sine_ring(7,1,false);
            for(auto& x:ring.nodes)x.initial_head=x.reservoir_head=100;
            for(auto& p:ring.pipes){p.initial_head_start=p.initial_head_end=100;p.initial_flow=.015;p.friction_flag=.02;}
            compare_stage_solvers(ring,method,{.04,.09,.13},"unanchored odd-loop Schur");
            for(bool source_only:{false,true}) {
                auto n=pump_case(source_only);n.nodes.back().initial_head=134;n.nodes.back().demand_coefficient=.02/std::sqrt(134.);
                n.nodes.back().demand_ramp={true,0,.4,1.15};n.nodes.push_back(node(5,134));
                n.pipes.back().start_node=5;n.pipes.back().initial_head_start=n.pipes.back().initial_head_end=134;n.pipes.back().reaches=3;
                for(auto& p:n.pipes)p.friction_flag=.022;
                ResistanceValve valve;valve.id=71;valve.upstream_node=3;valve.downstream_node=5;valve.resistance=5000;valve.initial_flow=.02;
                valve.smooth_ramp={true,.05,.4,.65};n.resistance_valves={valve};connect(n);
                compare_stage_solvers(n,method,{.04,.04,.07,.13,.22,.16},"combined pump valve PDD Schur");
            }
            for(double sign:{-1.,1.}) {
                auto n=valve_case(sign);n.resistance_valves[0].smooth_ramp={true,.04,.2,0};
                n.pipes[0].reaches=1;n.pipes[1].reaches=6;connect(n);
                compare_stage_solvers(n,method,{.04,.04,.04,.04,.04,.04,.04,.04},"closing reverse/forward valve Schur");
            }
            auto closed=pump_case();closed.nodes.back()=node(4,146,true);
            for(auto& p:closed.pipes)p.initial_flow=0;
            closed.pipes.back().initial_head_start=145;closed.pipes.back().initial_head_end=146;
            closed.nodes[2].initial_head=145;closed.constant_speed_pumps[0].initial_flow=0;closed.constant_speed_pumps[0].non_return=true;
            connect(closed);compare_stage_solvers(closed,method,{.04,.04,.08,.08},"closed non-return pump Schur");
        }
        // Both linear-algebra paths retain identical regularity rejection and
        // rollback after actual nonlinear stage work, not only invalid dt.
        for(auto solve:{CompactStageSolve::Full,CompactStageSolve::Condensed})
        for(auto method:{CompactMethod::Trapezoidal,CompactMethod::GaussLegendre4}) {
            rejected([&]{CompactSolver s(sine_ring(12,1,false),method,solve);},"both Schur/full reject unanchored even-loop rank failure");
            auto n=base();n.nodes={node(1,100,true),node(2,100)};n.nodes[1].demand=.01;n.nodes[1].demand_ramp={true,.05,0,1000};
            n.pipes={pipe(1,1,2,100,100,.01,3)};connect(n);
            CompactSolver s(n,method,solve);s.step(.04);const auto before=s.state();const auto heads=s.node_heads();
            const auto time=s.diagnostics().time;const auto steps=s.diagnostics().steps;const auto diagnostics=s.compact_diagnostics();
            rejected([&]{s.step(.2);},"both Schur/full reject sub-vapor nonlinear step");
            same_state(s.state(),before,0,0,"Schur/full failed-step state rollback");
            check(s.node_heads()==heads,"Schur/full failed-step head rollback");
            near(s.diagnostics().time,time,0,"Schur/full failed-step time rollback");
            check(s.diagnostics().steps==steps,"Schur/full failed-step counter rollback");
            near(s.compact_diagnostics().cumulative_storage_residual,diagnostics.cumulative_storage_residual,0,"Schur/full failed-step balance rollback");
            near(s.compact_diagnostics().max_stage_scaled_residual,diagnostics.max_stage_scaled_residual,0,"Schur/full failed-step residual rollback");
        }
        std::cout<<checks<<" original-space compact checks passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<"Compact test failed: "<<e.what()<<'\n';return 1;}
}
