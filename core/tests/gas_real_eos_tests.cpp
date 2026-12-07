#include "v50/gas.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <unordered_map>

namespace {
using namespace v50::gas;
constexpr double pi=3.14159265358979323846;
int checks=0;
void check(bool b,const char* m) {++checks;if(!b) throw std::runtime_error(m);}
void near(double a,double b,double tol,const char* m) {check(std::isfinite(a)&&std::abs(a-b)<=tol,m);}
template<class F> void rejects(F f,const char* m) {bool yes=false;try{f();}catch(const std::exception&){yes=true;}check(yes,m);}
Series flat(double x) {return {{0,100},{x,x}};}
Network base(int cells=8) {
    Network n;n.options.reaches=cells;n.options.dt=.13;n.options.duration=2;
    n.nodes={{"a",Kind::Pressure,5e6,flat(5e6)},{"b",Kind::Pressure,5e6,flat(5e6)}};
    Pipe p;p.id="p";p.start="a";p.end="b";p.length=1000;p.diameter=.6;p.initial_mass_flow=10;n.pipes={p};return n;
}
std::shared_ptr<const IsothermalEOS> table(const Network& n,bool nonlinear) {
    std::vector<double> p,rho;const double b2=n.options.gas_constant*n.options.temperature/n.options.molar_mass;
    for(int i=0;i<=200;++i) {
        const double pressure=2e6+3e4*i;p.push_back(pressure);
        rho.push_back(pressure/b2*(nonlinear?1+.07*pressure/1e6:1));
    }
    return std::make_shared<IsothermalEOS>(IsothermalEOS::tabulated({"test-table","analytic-test","gas_real_eos_tests.cpp",n.options.temperature,n.options.molar_mass,"fixed test composition"},p,rho));
}
void same(const std::vector<State>& a,const std::vector<State>& b,double p_tol=5e-7,double m_tol=2e-9) {
    check(a.size()==b.size(),"same pipe count");
    for(std::size_t k=0;k<a.size();++k) for(std::size_t j=0;j<a[k].pressure.size();++j) {
        near(a[k].pressure[j],b[k].pressure[j],p_tol,"pressure equality");near(a[k].mass_flow[j],b[k].mass_flow[j],m_tol,"flow equality");
    }
}
// Independent Colebrook fixed-point iteration; production uses Newton and an
// analytic derivative. All reference turbulent cases remain above Re=4000.
double friction(const Pipe& p,double m,double area) {
    if(p.friction_model==FrictionModel::Fixed) return p.friction/p.efficiency;
    const double re=std::abs(m)*p.diameter/(area*p.dynamic_viscosity);
    if(re==0) return 0;
    if(re<2300) return 64/re/p.efficiency;
    check(re>=4000,"reference avoids transition");
    double y=8;
    for(int i=0;i<100;++i) y=-2*std::log10(p.roughness/(3.7*p.diameter)+2.51*y/re);
    return 1/(y*y*p.efficiency);
}
double source(const Network& n,std::size_t k,double m,double pressure,double area) {
    const auto& p=n.pipes[k];return friction(p,m,area)*m*std::abs(m)/(2*p.diameter*area*n.eos->evaluate(pressure).density);
}
// Independent complete grid pressure assembly, without the production Thomas
// solve or Schur matrix. Nonlinear sources are supported with fixed heads;
// for free network nodes use frictionless pipes so the complete system is linear.
std::vector<State> dense_step(const Network& n,const std::vector<State>& old,double t,double dt) {
    std::unordered_map<std::string,int> nodes;int count=0;for(const auto& a:n.nodes) nodes[a.id]=count++;
    std::vector<std::vector<int>> ids;
    for(std::size_t k=0;k<old.size();++k) {
        std::vector<int> row(old[k].pressure.size());row.front()=nodes.at(n.pipes[k].start);row.back()=nodes.at(n.pipes[k].end);
        for(std::size_t j=1;j+1<row.size();++j) row[j]=count++;
        ids.push_back(row);
    }
    Eigen::MatrixXd matrix=Eigen::MatrixXd::Zero(count,count);Eigen::VectorXd rhs=Eigen::VectorXd::Zero(count);
    std::vector<std::vector<double>> kk(old.size()),ee(old.size()),plus(old.size()),minus(old.size());
    for(std::size_t k=0;k<old.size();++k) {
        const auto& s=old[k];const auto last=s.pressure.size()-1;
        kk[k].resize(last+1);ee[k].resize(last+1);plus[k].resize(last+1);minus[k].resize(last+1);
        for(std::size_t j=0;j<=last;++j) {
            const double speed=std::sqrt(n.eos->evaluate(s.pressure[j]).isothermal_speed_squared),cfl=speed*dt/s.dx,Y=s.area/speed;
            kk[k][j]=Y*(cfl+1/cfl)/2;ee[k][j]=Y*(cfl-1/cfl)/2;
        }
        for(std::size_t j=1;j<=last;++j) plus[k][j]=s.mass_flow[j-1]+kk[k][j-1]*s.pressure[j-1]-ee[k][j-1]*s.pressure[j]-.5*dt*source(n,k,s.mass_flow[j-1],s.pressure[j-1],s.area);
        for(std::size_t j=0;j<last;++j) minus[k][j]=s.mass_flow[j+1]-kk[k][j+1]*s.pressure[j+1]+ee[k][j+1]*s.pressure[j]-.5*dt*source(n,k,s.mass_flow[j+1],s.pressure[j+1],s.area);
        for(std::size_t j=0;j<=last;++j) {
            const int row=ids[k][j];
            if(j>0) {matrix(row,row)+=kk[k][j-1];matrix(row,ids[k][j-1])-=ee[k][j-1];rhs[row]+=plus[k][j];}
            if(j<last) {matrix(row,row)+=kk[k][j+1];matrix(row,ids[k][j+1])-=ee[k][j+1];rhs[row]-=minus[k][j];}
        }
    }
    for(const auto& node:n.nodes) {
        const int row=nodes.at(node.id);
        if(node.kind==Kind::Pressure) {matrix.row(row).setZero();matrix(row,row)=1;rhs[row]=node.boundary.at(t+dt);}
        else rhs[row]-=node.boundary.at(t+dt);
    }
    const auto pressure=matrix.fullPivLu().solve(rhs).eval();
    check((matrix*pressure-rhs).lpNorm<Eigen::Infinity>()<1e-6,"independent full pressure residual");
    auto out=old;
    for(std::size_t k=0;k<out.size();++k) {
        auto& s=out[k];const auto last=s.pressure.size()-1;
        for(std::size_t j=0;j<=last;++j) s.pressure[j]=pressure[ids[k][j]];
        for(std::size_t j=0;j<=last;++j) {
            const double value=j>0?plus[k][j]-kk[k][j-1]*s.pressure[j]+ee[k][j-1]*s.pressure[j-1]:minus[k][j]+kk[k][j+1]*s.pressure[j]-ee[k][j+1]*s.pressure[j+1];
            double lo=0,hi=std::abs(value);
            for(int i=0;i<90;++i) {double mid=.5*(lo+hi);if(mid+.5*dt*source(n,k,mid,s.pressure[j],s.area)>std::abs(value)) hi=mid;else lo=mid;}
            s.mass_flow[j]=std::copysign(.5*(lo+hi),value);
        }
    }
    return out;
}
Network loop() {
    auto n=base();n.nodes={{"a",Kind::Pressure,5e6,{{0,2,100},{5e6,5.03e6,5.03e6}}},{"b",Kind::Demand,5.03e6,flat(0)},{"c",Kind::Demand,4.98e6,flat(0)}};n.pipes.clear();
    auto add=[&](const char* id,const char* a,const char* b,double l,double d,int reaches) {Pipe p;p.id=id;p.start=a;p.end=b;p.length=l;p.diameter=d;p.reaches=reaches;n.pipes.push_back(p);};
    add("ab","a","b",400,.6,4);add("parallel","a","b",530,.5,7);add("bc","b","c",230,.7,1);add("ca","c","a",690,.4,11);
    n.eos=table(n,true);return n;
}
Network discrete_steady(FrictionModel model,int cells,double flow=20) {
    auto n=base(cells);n.eos=table(n,true);n.options.duration=4;n.options.dt=.3;auto& p=n.pipes[0];
    p.initial_mass_flow=flow;p.friction=.02;p.friction_model=model;p.roughness=5e-6;p.dynamic_viscosity=1.1e-5;p.efficiency=1.1;
    const double area=pi*p.diameter*p.diameter/4,dx=p.length/cells;p.initial_pressures.push_back(5e6);
    for(int j=0;j<cells;++j) {
        const double left=p.initial_pressures.back(),sl=source(n,0,flow,left,area);double lo=2.01e6,hi=7.99e6;
        for(int i=0;i<90;++i) {const double mid=.5*(lo+hi),residual=area*(mid-left)/dx+.5*(sl+source(n,0,flow,mid,area));if(residual>0)hi=mid;else lo=mid;}
        p.initial_pressures.push_back(.5*(lo+hi));
    }
    n.nodes[1].initial_pressure=p.initial_pressures.back();n.nodes[1].boundary=flat(n.nodes[1].initial_pressure);return n;
}
}
int main() {
try {
    for(double R:{8.314,universal_gas_constant}) for(double f:{0.,.02}) {
        auto n=base(16);n.options.gas_constant=R;n.pipes[0].friction=f;n.nodes[1].kind=Kind::Demand;n.nodes[1].boundary={{0,1,100},{10,15,15}};
        Solver ideal(n);n.eos=table(n,false);Solver tabulated(n);ideal.run();tabulated.run();same(ideal.state(),tabulated.state(),2e-6,5e-9);
        near(tabulated.diagnostics().gas_mass,ideal.diagnostics().gas_mass,1e-8,"ideal table inventory limit");
        check(tabulated.diagnostics().max_abs_corrected_mass_residual<1e-7,"ideal table storage identity");
    }
    {
        auto n=loop();Solver solver(n);auto ref=solver.state();double t=0;
        for(double dt:{.13,.8,.05,.37}) {ref=dense_step(n,ref,t,dt);solver.step(dt);t+=dt;same(solver.state(),ref,3e-6,3e-9);}
        check(solver.diagnostics().max_abs_corrected_mass_residual<2e-7,"real network three-term storage identity");
        check(std::abs(solver.diagnostics().nonlinear_density_correction)>1e-6,"nonlinear density correction measurable");
        check(std::abs(solver.diagnostics().variable_foot_correction)>1e-8,"variable foot correction measurable");
        auto rev=n;for(auto& p:rev.pipes) {std::swap(p.start,p.end);p.initial_mass_flow=-p.initial_mass_flow;}
        Solver a(n),b(rev);a.run();b.run();for(std::size_t k=0;k<a.state().size();++k)for(std::size_t j=0;j<a.state()[k].pressure.size();++j) {
            const auto r=a.state()[k].pressure.size()-1-j;near(a.state()[k].pressure[j],b.state()[k].pressure[r],2e-6,"real network orientation pressure");near(a.state()[k].mass_flow[j],-b.state()[k].mass_flow[r],2e-9,"real network orientation flow");
        }
    }
    for(auto model:{FrictionModel::Fixed,FrictionModel::Colebrook}) for(double flow:{-20.,20.}) {
        auto n=discrete_steady(model,12,flow);Solver steady(n);const auto initial=steady.state();steady.run();same(initial,steady.state(),4e-6,1e-8);
        auto pulse=n;pulse.nodes[0].boundary={{0,.5,100},{5e6,5.005e6,5.005e6}};Solver solver(pulse);auto ref=solver.state();double t=0;
        for(double dt:{.1,.2,.15}) {ref=dense_step(pulse,ref,t,dt);solver.step(dt);t+=dt;same(solver.state(),ref,2e-6,3e-9);}
        check(solver.diagnostics().max_abs_corrected_mass_residual<2e-7,"nonlinear friction three-term storage identity");
        auto demand=n;demand.nodes[1].kind=Kind::Demand;demand.nodes[1].boundary={{0,.01,100},{flow,flow*1.2,flow*1.2}};
        Solver transient(demand);transient.run();near(transient.state()[0].mass_flow.back(),flow*1.2,2e-8,"real EOS demand port implicit inverse");
        check(transient.diagnostics().max_abs_corrected_mass_residual<2e-7,"real demand storage identity");
    }
    {
        auto n=base();n.eos=table(n,true);n.nodes[1].kind=Kind::Demand;n.nodes[1].boundary={{0,.1,100},{10,1e7,1e7}};
        Solver fail(n);auto before=fail.state();const auto inventory=fail.diagnostics().gas_mass;
        rejects([&]{fail.step(.1);},"out-of-EOS-range demand must fail");same(fail.state(),before,0,0);near(fail.diagnostics().time,0,0,"failure time rollback");near(fail.diagnostics().gas_mass,inventory,0,"failure mass rollback");
        auto invalid=base();invalid.eos=table(invalid,true);invalid.nodes[0].boundary={{0,1,100},{5e6,9e6,9e6}};
        rejects([&]{Solver s(invalid);},"EOS pressure boundary range checked");
        invalid=base();invalid.eos=table(invalid,true);invalid.options.temperature+=1;rejects([&]{Solver s(invalid);},"EOS metadata consistency");
    }
    std::cout<<"gas real EOS: "<<checks<<" checks passed\n";return 0;
} catch(const std::exception& e) {std::cerr<<"gas real EOS after "<<checks<<" checks: "<<e.what()<<"\n";return 1;}
}
