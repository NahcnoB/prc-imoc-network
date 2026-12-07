#include "v50/gas.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace {
using namespace v50::gas;
constexpr double pi=3.1415926535897932384626433832795;
int checks=0;
void check(bool yes,const std::string& message) {++checks;if(!yes) throw std::runtime_error(message);}
void near(double value,double expected,double tolerance,const std::string& message) {
    check(std::isfinite(value)&&std::abs(value-expected)<=tolerance,message+": got "+std::to_string(value)+", expected "+std::to_string(expected));
}
template<class F> void rejected(F f,const std::string& message) {bool yes=false;try {f();} catch(const std::runtime_error&) {yes=true;}check(yes,message);}
Series constant(double value,double duration=100) {return {{0,duration},{value,value}};}
double speed(const Network& n) {return std::sqrt(universal_gas_constant*n.options.temperature/n.options.molar_mass);}
Network single(int cells=20) {
    Network n;n.options.duration=20;n.options.dt=.1;n.options.reaches=cells;
    n.nodes={{"supply",Kind::Pressure,5e6,constant(5e6)},{"far",Kind::Pressure,5e6,constant(5e6)}};
    Pipe p;p.id="pipe-101";p.start="supply";p.end="far";p.length=1000;p.diameter=.6;n.pipes={p};return n;
}
void same(const std::vector<State>& a,const std::vector<State>& b,double ptol,double mtol,const std::string& message) {
    check(a.size()==b.size(),message+" pipe count");
    for(std::size_t k=0;k<a.size();++k) {
        check(a[k].pressure.size()==b[k].pressure.size(),message+" grid count");
        for(std::size_t j=0;j<a[k].pressure.size();++j) {
            near(a[k].pressure[j],b[k].pressure[j],ptol,message+" pressure");
            near(a[k].mass_flow[j],b[k].mass_flow[j],mtol,message+" mass flow");
        }
    }
}
// Independent explicit acoustic characteristic construction, used only at CFL=1.
// Sources are trapezoidal; the local nonlinear scalar solve is bisection, not
// the production signed-quadratic inverse.
State explicit_single(const Network& n,const State& old,double t,double dt) {
    const auto& p=n.pipes[0];const double Y=old.area/old.speed;
    const double coefficient=p.friction*old.speed*old.speed/(2*p.diameter*old.area);
    auto source=[&](double m,double pressure) {return coefficient*m*std::abs(m)/pressure;};
    auto solve=[&](double rhs,double pressure) {
        double lo=0,hi=std::abs(rhs);
        for(int i=0;i<90;++i) {double mid=(lo+hi)/2;if(mid+.5*dt*source(mid,pressure)>std::abs(rhs)) hi=mid;else lo=mid;}
        return std::copysign((lo+hi)/2,rhs);
    };
    State s=old;const auto last=s.pressure.size()-1;
    for(std::size_t j=0;j<=last;++j) {
        double cp=0,cm=0;
        if(j>0) cp=old.mass_flow[j-1]+Y*old.pressure[j-1]-.5*dt*source(old.mass_flow[j-1],old.pressure[j-1]);
        if(j<last) cm=old.mass_flow[j+1]-Y*old.pressure[j+1]-.5*dt*source(old.mass_flow[j+1],old.pressure[j+1]);
        s.pressure[j]=j==0?n.nodes[0].boundary.at(t+dt):(j==last?n.nodes[1].boundary.at(t+dt):(cp-cm)/(2*Y));
        const double rhs=j==0?cm+Y*s.pressure[j]:(j==last?cp-Y*s.pressure[j]:(cp+cm)/2);
        s.mass_flow[j]=solve(rhs,s.pressure[j]);
    }
    return s;
}
// Direct, uncondensed frictionless pressure system on the complete grid. This
// reference never calls the production TDMA or endpoint Schur implementation.
std::vector<State> dense_reference(const Network& n,const std::vector<State>& old,double time,double dt) {
    std::unordered_map<std::string,int> node;int size=0;
    for(const auto& a:n.nodes) node[a.id]=size++;
    const int compressor_offset=size;size+=int(n.compressors.size());
    std::vector<std::vector<int>> grid;
    for(std::size_t k=0;k<old.size();++k) {
        std::vector<int> id(old[k].pressure.size());id.front()=node.at(n.pipes[k].start);id.back()=node.at(n.pipes[k].end);
        for(std::size_t j=1;j+1<id.size();++j) id[j]=size++;
        grid.push_back(id);
    }
    Eigen::MatrixXd a=Eigen::MatrixXd::Zero(size,size);Eigen::VectorXd rhs=Eigen::VectorXd::Zero(size);
    for(std::size_t k=0;k<old.size();++k) {
        const auto& s=old[k];const double alpha=s.speed*dt/s.dx,Y=s.area/s.speed;
        const double c=Y*(alpha+1/alpha)/2,e=Y*(alpha-1/alpha)/2;
        for(std::size_t j=0;j+1<s.pressure.size();++j) {
            const int u=grid[k][j],v=grid[k][j+1];
            a(u,u)+=c;a(u,v)-=e;a(v,u)-=e;a(v,v)+=c;
            rhs[u]+=c*s.pressure[j+1]-e*s.pressure[j]-s.mass_flow[j+1];
            rhs[v]+=c*s.pressure[j]-e*s.pressure[j+1]+s.mass_flow[j];
        }
    }
    for(const auto& nd:n.nodes) {
        const int i=node.at(nd.id);
        if(nd.kind==Kind::Pressure) {a.row(i).setZero();a(i,i)=1;rhs[i]=nd.boundary.at(time+dt);}
        else rhs[i]-=nd.boundary.at(time+dt);
    }
    for(std::size_t k=0;k<n.compressors.size();++k) {
        const auto& c=n.compressors[k];const int u=node.at(c.start),v=node.at(c.end),row=compressor_offset+int(k);
        if(n.nodes[u].kind==Kind::Demand) a(u,row)+=1;
        if(n.nodes[v].kind==Kind::Demand) a(v,row)-=1;
        a(row,u)=-c.ratio.at(time+dt);a(row,v)=1;
    }
    const Eigen::VectorXd pressure=a.fullPivLu().solve(rhs);
    check((a*pressure-rhs).lpNorm<Eigen::Infinity>()<1e-7,"independent dense residual");
    auto next=old;
    for(std::size_t k=0;k<old.size();++k) {
        const auto& s=old[k];const double alpha=s.speed*dt/s.dx,Y=s.area/s.speed;
        const double c=Y*(alpha+1/alpha)/2,e=Y*(alpha-1/alpha)/2;
        for(std::size_t j=0;j<s.pressure.size();++j) next[k].pressure[j]=pressure[grid[k][j]];
        for(std::size_t j=0;j<s.pressure.size();++j)
            next[k].mass_flow[j]=j==0?
                -c*s.pressure[1]+e*s.pressure[0]+s.mass_flow[1]+c*next[k].pressure[0]-e*next[k].pressure[1]:
                c*s.pressure[j-1]-e*s.pressure[j]+s.mass_flow[j-1]-c*next[k].pressure[j]+e*next[k].pressure[j-1];
    }
    return next;
}
Network network() {
    Network n;n.options.duration=5;n.options.dt=.17;
    n.nodes={{"A",Kind::Pressure,5e6,{{0,5},{5e6,5.02e6}}},{"C",Kind::Demand,5e6,constant(0)},
             {"B",Kind::Demand,5e6,constant(0)},{"D",Kind::Demand,5e6,constant(0)}};
    auto pipe=[&](std::string id,std::string a,std::string b,double length,double diameter,int reaches) {
        Pipe p;p.id=id;p.start=a;p.end=b;p.length=length;p.diameter=diameter;p.reaches=reaches;n.pipes.push_back(p);
    };
    pipe("odd-17","A","B",400,.6,4);pipe("parallel","A","B",350,.5,7);
    pipe("cycle1","B","C",250,.4,5);pipe("cycle2","C","A",500,.7,10);pipe("tail","B","D",200,.3,1);
    return n;
}
Network periodic(int cells,double alpha,double molar_mass) {
    Network n;n.options.molar_mass=molar_mass;n.options.duration=100;n.options.reaches=cells;
    n.nodes={{"ring",Kind::Demand,5.01e6,constant(0)}};
    Pipe p;p.id="loop";p.start=p.end="ring";p.length=1000;p.diameter=.6;
    for(int j=0;j<=cells;++j) p.initial_pressures.push_back(5e6+1e4*std::cos(2*pi*j/cells));
    n.pipes={p};n.options.dt=alpha*p.length/(speed(n)*cells);return n;
}
double acoustic_error(int cells,double molar_mass) {
    auto n=periodic(cells,4,molar_mass);n.options.duration=.23*1000/speed(n);
    Solver s(n);s.run();double error=0;
    for(int j=0;j<cells;++j) {
        const double phase=2*pi*j/cells,omega_t=2*pi*.23;
        const double exact=5e6+1e4*std::cos(phase)*std::cos(omega_t);
        error+=std::pow((s.state()[0].pressure[j]-exact)/1e4,2);
    }
    return std::sqrt(error/cells);
}
double steady_profile_drift(int cells) {
    auto n=single(cells);auto& p=n.pipes[0];p.friction=.03;p.initial_mass_flow=100;
    const double b=speed(n),area=pi*p.diameter*p.diameter/4;
    const double drop=p.friction*b*b*p.initial_mass_flow*p.initial_mass_flow*p.length/(p.diameter*area*area);
    const double end=std::sqrt(25e12-drop);n.nodes[1].initial_pressure=end;n.nodes[1].boundary=constant(end);
    for(int j=0;j<=cells;++j) p.initial_pressures.push_back(std::sqrt(25e12-drop*j/cells));
    n.options.dt=2*p.length/(b*cells);n.options.duration=p.length/b;
    Solver s(n);s.run();double drift=0;
    for(double m:s.state()[0].mass_flow) drift=std::max(drift,std::abs(m-p.initial_mass_flow));
    return drift;
}
Network compressed(double flow=10) {
    Network n;n.options.duration=4;n.options.dt=.1;
    n.nodes={{"supply",Kind::Pressure,5e6,constant(5e6)},
             {"discharge",Kind::Demand,6e6,constant(0)},
             {"load",Kind::Demand,6e6,constant(flow)}};
    Pipe p;p.id="pipe";p.start="discharge";p.end="load";p.length=500;p.diameter=.6;p.reaches=5;p.initial_mass_flow=flow;
    n.pipes={p};n.compressors={{"boost","supply","discharge",constant(1.2),flow,false}};return n;
}
}
int main() {
    try {
        // Range semantics are deliberate: no hidden endpoint clamping.
        {
            Series s{{0,2,5},{10,14,8}};near(s.at(1),12,0,"linear series");near(s.at(5),8,0,"last sample");
            rejected([&]{s.at(-.001);},"before boundary range");rejected([&]{s.at(5.001);},"after boundary range");
            rejected([]{Series{{0,0},{1,2}}.at(0);},"duplicate time");
        }
        // Both molar masses are independently supplied SI constants, not fits.
        for(double molar_mass:{.01604,.00201588}) {
            for(double friction:{0.,.015}) for(double initial_flow:{-10.,10.}) {
                auto n=single(24);n.options.molar_mass=molar_mass;n.pipes[0].friction=friction;n.pipes[0].initial_mass_flow=initial_flow;
                for(int j=0;j<=24;++j) n.pipes[0].initial_pressures.push_back(5e6+2e3*std::sin(pi*j/24));
                Solver s(n);State reference=s.state()[0];const double dt=s.state()[0].dx/speed(n);
                for(int i=0;i<12;++i) {
                    reference=explicit_single(n,reference,s.diagnostics().time,dt);s.step(dt);
                    same(s.state(),{reference},1e-7,2e-10,"CFL1 independent explicit equivalence");
                }
                check(s.diagnostics().max_characteristic_residual<1e-9,"nonlinear characteristic residual");
                check(s.diagnostics().max_abs_corrected_mass_residual<1e-8,"corrected source storage residual");
                if(friction==0) check(s.diagnostics().max_abs_physical_mass_residual<1e-8,"frictionless physical mass audit");
            }
            // Closed periodic pressure mode: analytic PRC dispersion relation.
            {
                const int cells=64,steps=3;auto n=periodic(cells,4,molar_mass);Solver s(n);
                const double old_mass=s.diagnostics().gas_mass;
                for(int i=0;i<steps;++i) s.step(n.options.dt);
                const double omega_dt=2*std::atan(4*std::tan(pi/cells));
                for(int j=0;j<=cells;++j) {
                    const double theta=2*pi*j/cells;
                    near(s.state()[0].pressure[j],5e6+1e4*std::cos(theta)*std::cos(steps*omega_dt),2e-6,"analytic PRC pressure phase");
                    near(s.state()[0].mass_flow[j],s.state()[0].area/speed(n)*1e4*std::sin(theta)*std::sin(steps*omega_dt),2e-9,"analytic PRC mass flow phase");
                }
                near(s.diagnostics().gas_mass,old_mass,1e-8,"closed acoustic gas inventory");
                near(s.diagnostics().boundary_mass_increment,0,0,"closed acoustic external mass");
            }
            const double e32=acoustic_error(32,molar_mass),e64=acoustic_error(64,molar_mass),e128=acoustic_error(128,molar_mass);
            check(e32/e64>3.5&&e64/e128>3.5,"acoustic convergence approximately second order");
            std::cout<<"acoustic molar_mass="<<molar_mass<<" normalized pressure RMS 32/64/128: "<<e32<<" "<<e64<<" "<<e128<<"\n";
        }
        // Heterogeneous mesh/area, loops, parallel pipes, a one-cell tail.
        {
            auto n=network();Solver s(n);auto reference=s.state();double time=0;
            for(double dt:{.17,.5,.03,1.1}) {
                reference=dense_reference(n,reference,time,dt);s.step(dt);time+=dt;
                same(s.state(),reference,3e-7,3e-10,"full-grid vs endpoint Schur");
                check(s.diagnostics().max_endpoint_residual<1e-9,"network continuity");
            }
            check(s.diagnostics().global_unknowns==n.nodes.size(),"only nodal pressures are global unknowns");
            auto reversed=n;
            for(auto& p:reversed.pipes) {std::swap(p.start,p.end);p.initial_mass_flow=-p.initial_mass_flow;std::reverse(p.initial_pressures.begin(),p.initial_pressures.end());}
            Solver a(n),b(reversed);a.run();b.run();
            for(std::size_t k=0;k<a.state().size();++k) for(std::size_t j=0;j<a.state()[k].pressure.size();++j) {
                const auto r=a.state()[k].pressure.size()-1-j;
                near(a.state()[k].pressure[j],b.state()[k].pressure[r],2e-7,"orientation-independent pressure");
                near(a.state()[k].mass_flow[j],-b.state()[k].mass_flow[r],5e-10,"orientation-independent signed flow");
            }
        }
        // A pressure-dependent nonlinear port source at high CFL, including
        // reversed orientation and a measured physical-storage defect.
        {
            auto n=single(16);n.options.duration=12;n.options.dt=1.3;
            n.nodes[1].kind=Kind::Demand;n.nodes[1].boundary={{0,3,12},{30,10,35}};
            n.nodes[0].boundary={{0,3,12},{5e6,5.1e6,5.05e6}};
            n.pipes[0].initial_mass_flow=30;n.pipes[0].friction=.03;
            Solver s(n);s.run();
            check(s.diagnostics().max_abs_physical_mass_residual>1e-5,"original crossed source has nonzero physical defect");
            check(s.diagnostics().max_abs_corrected_mass_residual<1e-7,"nonlinear gas storage correction identity");
            check(s.diagnostics().max_endpoint_residual<1e-8,"nonlinear pressure-dependent port continuity");
            auto rev=n;std::swap(rev.pipes[0].start,rev.pipes[0].end);rev.pipes[0].initial_mass_flow=-30;
            Solver r(rev);r.run();
            for(std::size_t j=0;j<s.state()[0].pressure.size();++j) {
                const auto k=s.state()[0].pressure.size()-1-j;
                near(s.state()[0].pressure[j],r.state()[0].pressure[k],1e-7,"nonlinear port orientation pressure");
                near(s.state()[0].mass_flow[j],-r.state()[0].mass_flow[k],1e-9,"nonlinear port orientation mass");
            }
            std::cout<<"frictional physical/corrected max storage residual kg: "<<s.diagnostics().max_abs_physical_mass_residual<<" "<<s.diagnostics().max_abs_corrected_mass_residual<<"\n";
        }
        // Independent exact one-cell quadratic boundary equation. This exercises
        // pressure-dependent port friction without a reference Newton solve.
        for(double molar_mass:{.01604,.00201588}) {
            auto n=single(1);n.options.molar_mass=molar_mass;const double dt=.7;
            n.nodes[1].kind=Kind::Demand;n.nodes[1].boundary={{0,dt,100},{30,45,45}};
            n.nodes[0].boundary={{0,dt,100},{5e6,5.1e6,5.1e6}};
            n.pipes[0].initial_mass_flow=30;n.pipes[0].friction=.15;
            Solver s(n);const auto& old=s.state()[0];
            const double alpha=old.speed*dt/old.dx,Y=old.area/old.speed;
            const double k=Y*(alpha+1/alpha)/2,ell=Y*(alpha-1/alpha)/2;
            const double source_coefficient=n.pipes[0].friction*old.speed*old.speed/(2*n.pipes[0].diameter*old.area);
            const double cp=(k-ell)*5e6+30-.5*dt*source_coefficient*30*30/5e6;
            const double linear=cp+ell*5.1e6-45;
            const double constant_term=.5*dt*source_coefficient*45*45;
            const double expected=(linear+std::sqrt(linear*linear-4*k*constant_term))/(2*k);
            s.step(dt);near(s.state()[0].pressure.back(),expected,2e-6,"independent nonlinear port quadratic root");
            near(s.state()[0].mass_flow.back(),45,1e-8,"nonlinear imposed demand");
        }
        {
            const double e8=steady_profile_drift(8),e16=steady_profile_drift(16),e32=steady_profile_drift(32);
            check(e8>1e-6,"analytic p-squared steady profile is not exact discrete equilibrium");
            check(e8/e16>3.5&&e16/e32>3.5,"analytic steady profile drift converges with mesh refinement");
            std::cout<<"analytic p-squared steady max flow drift 8/16/32 kg/s: "<<e8<<" "<<e16<<" "<<e32<<"\n";
        }
        // Exact run endpoint and every accepted-step callback; dt never remeshes.
        {
            auto n=single(13);n.options.dt=.3;n.options.duration=1;Solver s(n);std::vector<double> times;
            s.run([&](const Solver& v){times.push_back(v.diagnostics().time);});
            check(times.size()==5,"observer initial plus each accepted step");near(times.back(),1,0,"exact final run time");
            check(s.state()[0].pressure.size()==14,"fixed mesh independent of dt");near(s.diagnostics().dt,.1,1e-15,"shortened final step");
            for(const auto& p:s.state()[0].pressure) near(p,5e6,1e-7,"rest preservation");
        }
        // Input model guards; failed steps preserve public and private state.
        {
            auto n=compressed();Solver s(n);s.run();
            for(double p:s.state()[0].pressure) near(p,6e6,1e-7,"compressor constant-ratio equilibrium pressure");
            for(double q:s.state()[0].mass_flow) near(q,10,1e-9,"compressor constant-ratio equilibrium flow");
            near(s.compressor_state()[0].mass_flow,10,1e-9,"compressor at supply-only node flow");
            near(s.node_pressures()[0],5e6,1e-7,"supply-only node pressure exposed");
            check(s.diagnostics().global_unknowns==4,"compressor adds one flow unknown");
            check(s.diagnostics().max_abs_physical_mass_residual<1e-8,"compressor zero-volume mass audit");
            n.compressors[0].ratio={{0,1,4},{1.2,1.203,1.201}};
            n.compressors[0].allow_reverse_flow=true;
            n.nodes[2].boundary={{0,2,4},{10,12,9}};
            Solver dynamic(n);auto reference=dynamic.state();double time=0;
            for(double dt:{.2,.7,.1,1.,2.}) {
                reference=dense_reference(n,reference,time,dt);dynamic.step(dt);time+=dt;
                same(dynamic.state(),reference,2e-7,5e-10,"compressor vs independent uncondensed system");
                const auto& c=dynamic.compressor_state()[0];
                near(c.outlet_pressure,c.ratio*c.inlet_pressure,2e-8,"time-dependent pressure ratio");
                near(c.mass_flow,dynamic.state()[0].mass_flow.front(),1e-9,"compressor outlet mass continuity");
                check(dynamic.diagnostics().max_abs_physical_mass_residual<1e-8,"dynamic compressor physical storage");
            }
            auto reversed=n;std::swap(reversed.pipes[0].start,reversed.pipes[0].end);reversed.pipes[0].initial_mass_flow=-10;
            Solver a(n),b(reversed);a.run();b.run();
            near(a.compressor_state()[0].mass_flow,b.compressor_state()[0].mass_flow,1e-9,"compressor flow independent of pipe orientation");
            for(std::size_t j=0;j<a.state()[0].pressure.size();++j)
                near(a.state()[0].pressure[j],b.state()[0].pressure[a.state()[0].pressure.size()-1-j],2e-7,"compressor pipe orientation pressure");
            // Reverse flow is only the explicitly requested algebraic model,
            // not a turbine, compressor bypass, or energy conversion model.
            n=compressed(-10);rejected([&]{Solver wrong(n);},"undeclared reverse initial compressor flow");
            n.compressors[0].allow_reverse_flow=true;Solver backward(n);backward.run();
            near(backward.compressor_state()[0].mass_flow,-10,1e-9,"declared bidirectional algebra");
            n=compressed(0);n.nodes[2].boundary={{0,1,4},{0,-100,-100}};Solver blocked(n),fresh(n);
            const auto old=blocked.state();const auto cp=blocked.compressor_state()[0];const auto np=blocked.node_pressures();
            rejected([&]{blocked.step(1);},"computed reverse compressor flow rejected");
            same(blocked.state(),old,0,0,"reverse-flow rollback fields");
            near(blocked.compressor_state()[0].mass_flow,cp.mass_flow,0,"reverse-flow rollback compressor");
            check(blocked.node_pressures()==np&&blocked.diagnostics().steps==0,"reverse-flow rollback node pressure and time");
            n=compressed();n.compressors[0].ratio.values={.9,.9};rejected([&]{Solver wrong(n);},"compression ratio below one");
            n=compressed();n.compressors[0].ratio.values={1.3,1.3};rejected([&]{Solver wrong(n);},"initial ratio mismatch");
            n=compressed();n.compressors[0].end="missing";rejected([&]{Solver wrong(n);},"unknown compressor endpoint");
            n=compressed();n.compressors.push_back(n.compressors[0]);n.compressors.back().id="parallel";
            rejected([&]{Solver wrong(n);},"compressor-only parallel circulation rejected");
            n=compressed();n.nodes[1].kind=Kind::Pressure;n.nodes[1].boundary=constant(6e6);
            rejected([&]{Solver wrong(n);},"compressor between two pressure nodes is underdetermined");
            n=compressed();n.options.gas_constant=0;rejected([&]{Solver wrong(n);},"invalid explicit gas constant");
        }
        // Both sides of an internal compressor have unknown pressure. Compare
        // its nonsymmetric saddle system to an uncondensed independent solve.
        {
            auto n=compressed();n.nodes[0].boundary={{0,4},{5e6,5.005e6}};
            n.nodes.push_back({"inlet",Kind::Demand,5e6,constant(0)});
            Pipe upstream=n.pipes[0];upstream.id="upstream";upstream.start="supply";upstream.end="inlet";upstream.length=300;upstream.reaches=3;
            n.pipes.push_back(upstream);n.compressors[0].start="inlet";
            n.compressors[0].ratio={{0,2,4},{1.2,1.201,1.2}};n.compressors[0].allow_reverse_flow=true;
            Solver s(n);auto reference=s.state();double time=0;
            for(double dt:{.1,.4,.5,1.,2.}) {
                reference=dense_reference(n,reference,time,dt);s.step(dt);time+=dt;
                same(s.state(),reference,3e-7,6e-10,"internal compressor independent system");
                check(s.diagnostics().max_endpoint_residual<1e-9,"internal compressor mass balance");
                check(s.diagnostics().max_abs_physical_mass_residual<1e-8,"internal compressor cancels in global inventory");
            }
            // With ratio one, reversing the algebraic link is exactly the same
            // physical connection if its signed flow is reversed explicitly.
            n.nodes[1].initial_pressure=n.nodes[2].initial_pressure=5e6;
            n.compressors[0].ratio=constant(1);auto reversed=n;
            std::swap(reversed.compressors[0].start,reversed.compressors[0].end);
            reversed.compressors[0].initial_mass_flow=-10;
            Solver a(n),b(reversed);a.run();b.run();same(a.state(),b.state(),2e-7,1e-9,"unity compressor orientation");
            near(a.compressor_state()[0].mass_flow,-b.compressor_state()[0].mass_flow,1e-9,"reversed unity compressor signed flow");
        }
        // Input model guards; failed steps preserve public and private state.
        {
            auto n=single();n.options.molar_mass=0;rejected([&]{Solver s(n);},"zero molar mass");
            n=single();n.options.temperature=-1;rejected([&]{Solver s(n);},"negative temperature");
            n=single();n.nodes[0].initial_pressure=0;rejected([&]{Solver s(n);},"nonpositive absolute pressure");
            n=single();n.pipes[0].friction=-1;rejected([&]{Solver s(n);},"negative friction");
            n=single();n.pipes[0].initial_mass_flow=1e5;rejected([&]{Solver s(n);},"initial Mach guard");
            n=single();n.nodes[1].kind=Kind::Demand;n.nodes[1].boundary=constant(2);rejected([&]{Solver s(n);},"inconsistent initial demand");
            n=single();n.pipes[0].initial_pressures={5e6,5e6};rejected([&]{Solver s(n);},"wrong initial profile size");
            n=single();n.options.duration=1;n.nodes[0].boundary=constant(5e6,1);n.nodes[1].boundary=constant(5e6,1);
            Solver s(n),fresh(n);const auto old=s.state();rejected([&]{s.step(2);},"time series extrapolation rejected");
            same(s.state(),old,0,0,"out-of-range step transactional state");near(s.diagnostics().time,0,0,"failed step time unchanged");
            s.step(.1);fresh.step(.1);same(s.state(),fresh.state(),0,0,"private state unchanged after failure");
            n=single();n.options.max_mach=.001;n.nodes[0].boundary={{0,.1,100},{5e6,8e6,8e6}};
            Solver m(n);const auto start=m.state();rejected([&]{m.step(.1);},"forward Mach guard");
            same(m.state(),start,0,0,"Mach-rejected step transactional state");near(m.diagnostics().time,0,0,"Mach failure time unchanged");
            n=single();n.nodes[1].kind=Kind::Demand;n.nodes[1].boundary={{0,.1,100},{0,1e6,1e6}};
            Solver negative(n);const auto before=negative.state();rejected([&]{negative.step(.1);},"impossible positive-pressure demand rejected");
            same(negative.state(),before,0,0,"pressure-rejected step transactional state");
            n=single(1);n.options.max_iterations=1;n.pipes[0].initial_mass_flow=30;n.pipes[0].friction=.15;
            n.nodes[1].kind=Kind::Demand;n.nodes[1].boundary={{0,.7,100},{30,45,45}};
            n.nodes[0].boundary={{0,.7,100},{5e6,5.1e6,5.1e6}};
            Solver bounded(n);const auto original=bounded.state();const double inventory=bounded.diagnostics().gas_mass;
            rejected([&]{bounded.step(.7);},"bounded nonlinear iteration failure");
            same(bounded.state(),original,0,0,"iteration-limit failure transactional state");
            near(bounded.diagnostics().gas_mass,inventory,0,"iteration-limit failure inventory unchanged");
            check(bounded.diagnostics().steps==0&&bounded.diagnostics().time==0,"iteration-limit failure does not commit diagnostics");
        }
        std::cout<<"gas PRC: "<<checks<<" checks passed\n";return 0;
    } catch(const std::exception& e) {std::cerr<<"gas PRC test failure after "<<checks<<" checks: "<<e.what()<<"\n";return 1;}
}
