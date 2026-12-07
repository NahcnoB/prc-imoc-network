#include "v50/prc.hpp"
#include "v50/physics.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace {
int checks=0;
void check(bool ok,const std::string& message) {++checks;if(!ok) throw std::runtime_error(message);}
void near(double value,double expected,double tol,const std::string& message) {check(std::isfinite(value)&&std::abs(value-expected)<=tol,message+": got "+std::to_string(value)+", expected "+std::to_string(expected));}
template<class F> void rejected(F f,const std::string& message) {bool threw=false;try {f();} catch(const std::runtime_error&) {threw=true;}check(threw,message);}
void connect(v50::Network& n) {
    for(auto& node:n.nodes) {node.starts.clear();node.ends.clear();}
    for(const auto& p:n.pipes) for(auto& node:n.nodes) {
        if(node.id==p.start_node) node.starts.push_back(p.id);
        if(node.id==p.end_node) node.ends.push_back(p.id);
    }
}
v50::Network single(double head=100,double velocity=1) {
    using namespace v50;
    Network n;n.options.reaches=20;n.options.dt=.05;n.options.duration=.5;n.options.friction=Friction::Fixed;n.options.cavitation=Cavitation::None;
    Pipe p;p.id=1;p.start_node=1;p.end_node=2;p.length=1000;p.diameter=.1;p.wave_speed=1000;p.friction_flag=0;
    p.initial_head_start=p.initial_head_end=head;p.initial_flow=p.area()*velocity;n.pipes={p};
    Node a;a.id=1;a.kind=NodeKind::Reservoir;a.reservoir_head=head;
    Node b;b.id=2;b.kind=NodeKind::Valve;b.valve.closing_time=0;b.valve.start_time=.05;b.valve.closure_exponent=1;b.valve.outlet_head=head;
    n.nodes={a,b};connect(n);return n;
}
v50::Network periodic(int cells,double alpha) {
    using namespace v50;auto n=single();n.pipes.clear();n.nodes.clear();n.options.reaches=1;
    n.options.dt=alpha/cells;n.options.duration=.25;
    for(int i=0;i<cells;++i) {
        Node node;node.id=100+3*i;n.nodes.push_back(node);
        Pipe p;p.id=1000+7*i;p.start_node=node.id;p.end_node=100+3*((i+1)%cells);
        p.length=1000./cells;p.diameter=.1;p.wave_speed=1000;p.friction_flag=0;p.initial_flow=0;
        p.initial_head_start=100+std::cos(2*pi*i/cells);p.initial_head_end=100+std::cos(2*pi*(i+1)/cells);n.pipes.push_back(p);
    }
    connect(n);return n;
}
// Deliberately uncondensed, dense, frictionless reference. Every grid segment
// contributes its two characteristic pressure rows directly to the global grid.
std::vector<v50::PipeState> full_grid_reference(const v50::Network& n,const std::vector<v50::PipeState>& old,double dt) {
    std::unordered_map<int,int> node_id;
    int size=0;for(const auto& node:n.nodes) node_id[node.id]=size++;
    std::vector<std::vector<int>> grid;
    for(std::size_t k=0;k<old.size();++k) {
        std::vector<int> ids(old[k].h.size());ids.front()=node_id.at(n.pipes[k].start_node);ids.back()=node_id.at(n.pipes[k].end_node);
        for(std::size_t j=1;j+1<ids.size();++j) ids[j]=size++;
        grid.push_back(ids);
    }
    Eigen::MatrixXd matrix=Eigen::MatrixXd::Zero(size,size);Eigen::VectorXd rhs=Eigen::VectorXd::Zero(size);
    for(std::size_t k=0;k<old.size();++k) {
        const auto& s=old[k];const double alpha=s.speed*dt/s.dx;
        const double a=(alpha*alpha+1)/(2*alpha*s.B),b=(alpha*alpha-1)/(2*alpha*s.B);
        for(std::size_t j=0;j+1<s.h.size();++j) {
            const int left=grid[k][j],right=grid[k][j+1];
            matrix(left,left)+=a;matrix(left,right)-=b;matrix(right,left)-=b;matrix(right,right)+=a;
            rhs[left]+=a*s.h[j+1]-b*s.h[j]-s.q_left[j+1];
            rhs[right]+=a*s.h[j]-b*s.h[j+1]+s.q_right[j];
        }
    }
    for(const auto& node:n.nodes) {
        const int id=node_id.at(node.id);rhs[id]-=node.demand_at(dt);
        if(node.kind==v50::NodeKind::Reservoir) {matrix.row(id).setZero();matrix(id,id)=1;rhs[id]=node.reservoir_head;}
    }
    const Eigen::VectorXd head=matrix.fullPivLu().solve(rhs);
    check((matrix*head-rhs).lpNorm<Eigen::Infinity>()<1e-11,"full-grid dense reference residual");
    auto next=old;
    for(std::size_t k=0;k<old.size();++k) {
        const auto& s=old[k];const double alpha=s.speed*dt/s.dx;
        const double a=(alpha*alpha+1)/(2*alpha*s.B),b=(alpha*alpha-1)/(2*alpha*s.B);
        for(std::size_t j=0;j<s.h.size();++j) next[k].h[j]=head[grid[k][j]];
        for(std::size_t j=0;j<s.h.size();++j) {
            const double q=j==0?
                -a*s.h[1]+b*s.h[0]+s.q_left[1]+a*next[k].h[0]-b*next[k].h[1]:
                a*s.h[j-1]-b*s.h[j]+s.q_right[j-1]-a*next[k].h[j]+b*next[k].h[j-1];
            next[k].q_left[j]=next[k].q_right[j]=q;
        }
    }
    return next;
}
}
int main() {
    using namespace v50;
    try {
        // At CFL=1 and zero friction the PRC correction vanishes exactly.
        {
            auto n=single();PrcSolver prc(n);Solver explicit_moc(n);
            for(int step=0;step<30;++step) {
                prc.step(.05);explicit_moc.step(.05);
                for(std::size_t j=0;j<prc.state()[0].h.size();++j) {
                    near(prc.state()[0].h[j],explicit_moc.state()[0].h[j],3e-10,"CFL1 explicit pressure equivalence");
                    near(prc.state()[0].q_right[j],explicit_moc.state()[0].q_right[j],3e-13,"CFL1 explicit flow equivalence");
                }
            }
            near(prc.state()[0].h.back(),100+1000/9.81,2e-9,"Joukowsky head");
            check(prc.prc_diagnostics().global_unknowns==3,"Schur has only two endpoint heads and valve flow");
        }
        // Splitting a pipe into degree-two junctions must preserve the scheme.
        {
            auto whole=single();whole.options.dt=.2;whole.options.duration=.8;
            auto split=whole;split.pipes.clear();split.nodes.clear();
            for(int i=0;i<=10;++i) {Node node;node.id=i+1;if(i==0) node=whole.nodes[0];if(i==10) {node=whole.nodes[1];node.id=11;}split.nodes.push_back(node);}
            for(int i=0;i<10;++i) {Pipe p=whole.pipes[0];p.id=i+1;p.start_node=i+1;p.end_node=i+2;p.length=100;p.reaches=2;split.pipes.push_back(p);}
            connect(split);PrcSolver a(whole),b(split);a.run();b.run();
            for(int k=0;k<10;++k) for(int j=0;j<=2;++j) {
                near(b.state()[k].h[j],a.state()[0].h[k*2+j],2e-8,"series split pressure invariance");
                near(b.state()[k].q_right[j],a.state()[0].q_right[k*2+j],2e-11,"series split flow invariance");
            }
        }
        // Direct global-grid assembly checks Schur signs and parallel accumulation
        // with heterogeneous characteristic impedances and interior grid counts.
        for(double alpha:{.25,1.,4.,10.}) {
            auto n=periodic(6,alpha);
            for(std::size_t k=0;k<n.pipes.size();++k) {n.pipes[k].reaches=int(k%3)+2;n.pipes[k].diameter=.08+.01*k;}
            auto parallel=n.pipes[0];parallel.id=9999;parallel.diameter=.17;n.pipes.push_back(parallel);connect(n);
            n.options.dt=.02*alpha;PrcSolver s(n);
            const auto reference=full_grid_reference(n,s.state(),n.options.dt);s.step(n.options.dt);
            for(std::size_t k=0;k<reference.size();++k) for(std::size_t j=0;j<reference[k].h.size();++j) {
                near(s.state()[k].h[j],reference[k].h[j],2e-9,"Schur/full-grid pressure equivalence");
                near(s.state()[k].q_right[j],reference[k].q_right[j],2e-12,"Schur/full-grid flow equivalence");
            }
        }
        // Parallel pipes, reversed orientation, unequal lengths and grid counts.
        {
            auto n=single(1000);n.nodes[1].kind=NodeKind::Junction;n.nodes[1].demand=2*n.pipes[0].initial_flow;
            n.nodes[1].demand_ramp.enabled=true;n.nodes[1].demand_ramp.start=.1;n.nodes[1].demand_ramp.duration=.3;n.nodes[1].demand_ramp.multiplier=1.25;
            n.pipes[0].reaches=7;Pipe second=n.pipes[0];second.id=87;second.length=1500;second.reaches=11;n.pipes.push_back(second);
            n.options.dt=.2;n.options.duration=.8;connect(n);
            auto reverse=n;auto& p=reverse.pipes[1];std::swap(p.start_node,p.end_node);std::swap(p.initial_head_start,p.initial_head_end);p.initial_flow*=-1;connect(reverse);
            PrcSolver a(n),b(reverse);a.run();b.run();
            check(a.state()[0].h.size()==8&&a.state()[1].h.size()==12,"per-pipe fixed mesh");
            for(std::size_t k=0;k<2;++k) for(std::size_t j=0;j<a.state()[k].h.size();++j) {
                const auto other=k==0?j:a.state()[k].h.size()-1-j;
                near(a.state()[k].h[j],b.state()[k].h[other],3e-8,"pipe orientation pressure invariance");
                near(a.state()[k].q_right[j],(k==0?1:-1)*b.state()[k].q_right[other],3e-11,"pipe orientation flow invariance");
            }
            const double out=a.state()[0].q_right.back()+a.state()[1].q_right.back();
            near(out,n.nodes[1].demand_at(.8),1e-11,"parallel node prescribed demand continuity");
            auto small_dt=n;small_dt.options.dt=.0001;PrcSolver small(small_dt);
            for(int k=0;k<2;++k) near(small.state()[k].dx,a.state()[k].dx,0,"mesh independent of time step");
        }
        // Supplied steady states are preserved, including friction and elevation.
        for(auto friction:{Friction::Fixed,Friction::QuasiSteady}) for(double alpha:{.25,1.,4.,10.}) {
            auto n=single(100,.1);n.options.friction=friction;n.options.dt=.05*alpha;n.options.duration=2;
            n.nodes[1].kind=NodeKind::Junction;n.nodes[1].demand=n.pipes[0].initial_flow;n.nodes[1].elevation=30;
            auto& p=n.pipes[0];const double re=.1*p.diameter/n.options.viscosity;
            const double f=friction==Friction::Fixed?.02:darcy_factor(re,0);
            p.friction_flag=f;p.initial_head_end=100-f*p.length*.1*.1/(2*9.81*p.diameter);
            PrcSolver s(n);s.run();
            for(std::size_t j=0;j<s.state()[0].h.size();++j) {
                const double expected=100+(p.initial_head_end-100)*j/(s.state()[0].h.size()-1);
                near(s.state()[0].h[j],expected,2e-8,"frictional sloping steady head preservation");
                near(s.state()[0].q_right[j],p.initial_flow,2e-11,"frictional steady flow preservation");
            }
        }
        // Hydrostatic rest in a closed loop, including initially zero velocities.
        {
            auto n=periodic(8,4);n.options.friction=Friction::QuasiSteady;
            for(auto& node:n.nodes) node.elevation=10;
            for(auto& p:n.pipes) p.initial_head_start=p.initial_head_end=100;
            PrcSolver s(n);s.run();for(const auto& p:s.state()) for(double h:p.h) near(h,100,2e-9,"loop hydrostatic rest");
        }
        // Nonlinear inline-valve coupling has independent heads on both sides.
        {
            auto n=single(100,.1);n.options.reaches=10;n.options.dt=.2;n.options.duration=.6;
            const double drop=.02*1000*.1*.1/(2*9.81*.1);
            n.pipes[0].friction_flag=.02;n.pipes[0].initial_head_end=100-drop;
            Pipe p=n.pipes[0];p.id=3;p.start_node=2;p.end_node=3;p.initial_head_start=20+drop;p.initial_head_end=20;n.pipes.push_back(p);
            n.nodes[1].valve.start_time=0;n.nodes[1].valve.closing_time=1;
            Node reservoir;reservoir.id=3;reservoir.kind=NodeKind::Reservoir;reservoir.reservoir_head=20;n.nodes.push_back(reservoir);connect(n);
            const double resistance=(100-20-2*drop)/(p.initial_flow*p.initial_flow);
            PrcSolver s(n);s.run();const auto& state=s.state();const double q=state[0].q_right.back();
            near(q,state[1].q_left.front(),1e-11,"inline valve flow continuity");
            near(state[0].h.back()-state[1].h.front(),resistance*q*std::abs(q)/(.4*.4),2e-8,"inline valve nonlinear head relation");
            check(s.prc_diagnostics().max_characteristic_residual<1e-11,"reconstructed nonlinear characteristic residual");
        }
        // Fourier phase relation tan(Omega dt/2)=alpha tan(theta/2), plus refinement.
        double prior_error=0;
        for(int count:{32,64,128}) {
            const double alpha=4;auto n=periodic(count,alpha);PrcSolver s(n);s.run();
            double coefficient=0;
            for(int i=0;i<count;++i) coefficient+=(s.state()[i].h.front()-100)*std::cos(2*pi*i/count)*2/count;
            const double omega=2/n.options.dt*std::atan(alpha*std::tan(pi/count));
            near(coefficient,std::cos(omega*n.options.duration),3e-10,"analytic PRC dispersion relation");
            const double error=std::abs(coefficient); // continuum cos(2pi * .25)=0
            if(prior_error>0) check(prior_error/error>3.5&&prior_error/error<4.5,"second-order phase convergence");
            prior_error=error;
            std::cout<<"phase cells="<<count<<" amplitude_error="<<error<<"\n";
        }
        // Final shortened dt keeps the same grid and produces a final output row.
        {
            auto n=single(100,0);n.nodes[1].kind=NodeKind::Junction;n.nodes[1].demand=0;
            n.options.dt=.2;n.options.duration=.45;n.options.output_every=10;PrcSolver s(n);std::vector<double> times;
            s.run([&](double t,const auto&,const auto&){times.push_back(t);});
            check(times.size()==4,"observer sees every step despite output cadence");near(times.back(),.45,1e-15,"exact final output time");near(s.diagnostics().dt,.05,1e-15,"shortened last step");
        }
        // A rejected physical step must not commit pressure, flow, or time.
        {
            auto n=single(20,0);n.nodes[1].kind=NodeKind::Junction;n.nodes[1].demand=1;
            PrcSolver s(n);const auto old=s.state();rejected([&]{s.step(.05);},"single-phase vapor crossing rejected");
            near(s.diagnostics().time,0,0,"failed step time unchanged");check(s.diagnostics().steps==0,"failed step counter unchanged");
            check(s.state()[0].h==old[0].h&&s.state()[0].q_right==old[0].q_right,"failed step state unchanged");
            n.options.allow_subvapor=true;PrcSolver mathematical(n);mathematical.step(.05);
            check(mathematical.state()[0].h.back()<n.options.vapor_head,"explicit mathematical sub-vapor override");
            near(mathematical.diagnostics().time,.05,0,"mathematical test override advances accepted step");
        }
        {
            auto n=single();n.options.cavitation=Cavitation::DVCM;rejected([&]{PrcSolver s(n);},"DVCM explicitly rejected");
            n.options.cavitation=Cavitation::None;n.leaks.push_back({1,.5,1e-5,.6});rejected([&]{PrcSolver s(n);},"leak explicitly rejected");
            n.leaks.clear();n.options.friction=Friction::Brunone;rejected([&]{PrcSolver s(n);},"unsteady friction explicitly rejected");
        }
        std::cout<<"PRC tests passed: "<<checks<<" checks\n";return 0;
    } catch(const std::exception& e) {std::cerr<<"PRC test failure: "<<e.what()<<"\n";return 1;}
}
