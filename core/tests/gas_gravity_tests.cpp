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
double maximum_pressure_difference=0,maximum_flow_difference=0,maximum_storage_residual=0;
void check(bool b,const char* m) {++checks;if(!b) throw std::runtime_error(m);}
void near(double a,double b,double tol,const char* m) {check(std::isfinite(a)&&std::abs(a-b)<=tol,m);}
template<class F> void rejects(F f,const char* m) {bool yes=false;try{f();}catch(const std::exception&){yes=true;}check(yes,m);}
Series flat(double x) {return {{0,1000},{x,x}};}
EosPoint material(const Network& n,double p) {
    if(n.eos) return n.eos->evaluate(p);
    const double b2=n.options.gas_constant*n.options.temperature/n.options.molar_mass;
    return {p/b2,1/b2,b2};
}
std::shared_ptr<const IsothermalEOS> table(const Network& n,bool nonlinear) {
    std::vector<double> p,rho;const double b2=n.options.gas_constant*n.options.temperature/n.options.molar_mass;
    for(int i=0;i<=200;++i) {const double q=2e6+3e4*i;p.push_back(q);rho.push_back(q/b2*(nonlinear?1+.07*q/1e6:1));}
    return std::make_shared<IsothermalEOS>(IsothermalEOS::tabulated({"gravity-test","analytic-test","gas_gravity_tests.cpp",n.options.temperature,n.options.molar_mass,"fixed"},p,rho));
}
double area(const Pipe& p) {return pi*p.diameter*p.diameter/4;}
double slope(const Network& n,const Pipe& p) {
    double a=0,b=0;for(const auto& node:n.nodes) {if(node.id==p.start)a=node.elevation;if(node.id==p.end)b=node.elevation;}
    return (b-a)/p.length;
}
double friction(const Pipe& p,double m) {
    if(p.friction_model==FrictionModel::Fixed) return p.friction/p.efficiency;
    const double re=std::abs(m)*p.diameter/(area(p)*p.dynamic_viscosity);
    if(re==0) return 0;
    if(re<=2300) return 64/re/p.efficiency;
    auto turbulent=[&](double r) {double w=8;for(int i=0;i<120;++i)w=-2*std::log10(p.roughness/(3.7*p.diameter)+2.51*w/r);return 1/(w*w);};
    if(re<4000) return (64./2300+(re-2300)/1700*(turbulent(4000)-64./2300))/p.efficiency;
    return turbulent(re)/p.efficiency;
}
double source(const Network& n,const Pipe& p,double m,double pressure) {
    const double rho=material(n,pressure).density;
    return friction(p,m)*m*std::abs(m)/(2*p.diameter*area(p)*rho)+
        (n.options.include_gravity?area(p)*n.options.gravity*slope(n,p)*rho:0);
}
Network base(int cells=8,bool nonlinear=false,double flow=0) {
    Network n;n.options.reaches=cells;n.options.dt=.1;n.options.duration=20;n.options.include_gravity=true;
    n.nodes={{"a",Kind::Pressure,5e6,flat(5e6),0},{"b",Kind::Demand,5e6,flat(flow),300}};
    Pipe p;p.id="ab";p.start="a";p.end="b";p.length=1000;p.diameter=.6;p.initial_mass_flow=flow;n.pipes={p};
    if(nonlinear)n.eos=table(n,true);return n;
}
void discrete_initial(Network& n) {
    auto& p=n.pipes.front();const int cells=p.reaches?p.reaches:n.options.reaches;const double dx=p.length/cells;
    p.initial_pressures={n.nodes.front().initial_pressure};
    for(int j=0;j<cells;++j) {
        const double left=p.initial_pressures.back(),sl=source(n,p,p.initial_mass_flow,left);double lo=2.1e6,hi=7.9e6;
        for(int it=0;it<100;++it) {const double mid=.5*(lo+hi),r=area(p)*(mid-left)/dx+.5*(sl+source(n,p,p.initial_mass_flow,mid));if(r>0)hi=mid;else lo=mid;}
        p.initial_pressures.push_back(.5*(lo+hi));
    }
    n.nodes.back().initial_pressure=p.initial_pressures.back();
    if(n.nodes.back().kind==Kind::Pressure)n.nodes.back().boundary=flat(n.nodes.back().initial_pressure);
}
void same(const std::vector<State>& a,const std::vector<State>& b,double pt=5e-6,double mt=1e-8) {
    check(a.size()==b.size(),"pipe count");for(std::size_t k=0;k<a.size();++k)for(std::size_t j=0;j<a[k].pressure.size();++j) {
        maximum_pressure_difference=std::max(maximum_pressure_difference,std::abs(a[k].pressure[j]-b[k].pressure[j]));
        maximum_flow_difference=std::max(maximum_flow_difference,std::abs(a[k].mass_flow[j]-b[k].mass_flow[j]));
        near(a[k].pressure[j],b[k].pressure[j],pt,"pressure comparison");near(a[k].mass_flow[j],b[k].mass_flow[j],mt,"flow comparison");
    }
}
// Solve all pressure and flow unknowns together from the original two
// characteristics plus node balances. No Schur/Thomas/scalar inverse and no
// production Jacobian: a centered finite-difference dense Newton reference.
std::vector<State> full_step(const Network& n,const std::vector<State>& old,double t,double dt) {
    std::unordered_map<std::string,int> nodeid;int dim=0;for(const auto& a:n.nodes)nodeid[a.id]=dim++;
    std::vector<std::vector<int>> pp,mm;std::vector<std::vector<double>> kk,ee;
    for(std::size_t k=0;k<old.size();++k) {
        std::vector<int> p(old[k].pressure.size()),m(p.size());p.front()=nodeid.at(n.pipes[k].start);p.back()=nodeid.at(n.pipes[k].end);
        for(std::size_t j=1;j+1<p.size();++j)p[j]=dim++;
        pp.push_back(p);mm.push_back(m);
    }
    const int np=dim;
    for(auto& row:mm)for(auto& v:row)v=dim++;
    Eigen::VectorXd x(dim);
    for(std::size_t k=0;k<old.size();++k) {
        const auto& s=old[k];std::vector<double> c(s.pressure.size()),e(c.size());
        for(std::size_t j=0;j<c.size();++j) {x[pp[k][j]]=s.pressure[j];x[mm[k][j]]=s.mass_flow[j];const double chi=material(n,s.pressure[j]).drho_dp;c[j]=.5*s.area*(dt/s.dx+s.dx*chi/dt);e[j]=.5*s.area*(dt/s.dx-s.dx*chi/dt);}
        kk.push_back(c);ee.push_back(e);
    }
    auto residual=[&](const Eigen::VectorXd& v) {
        Eigen::VectorXd r=Eigen::VectorXd::Zero(dim);int row=int(n.nodes.size());
        for(std::size_t i=0;i<n.nodes.size();++i)r[i]=n.nodes[i].kind==Kind::Pressure?(v[i]-n.nodes[i].boundary.at(t+dt))*1e-4:n.nodes[i].boundary.at(t+dt);
        for(std::size_t k=0;k<old.size();++k) {
            const auto& s=old[k];const auto& p=n.pipes[k];const auto last=s.pressure.size()-1;
            const int a=nodeid.at(p.start),b=nodeid.at(p.end);
            if(n.nodes[a].kind==Kind::Demand)r[a]+=v[mm[k][0]];
            if(n.nodes[b].kind==Kind::Demand)r[b]-=v[mm[k][last]];
            for(std::size_t j=1;j<=last;++j)r[row++]=v[mm[k][j]]+kk[k][j-1]*v[pp[k][j]]-ee[k][j-1]*v[pp[k][j-1]]-
                s.mass_flow[j-1]-kk[k][j-1]*s.pressure[j-1]+ee[k][j-1]*s.pressure[j]+.5*dt*(source(n,p,s.mass_flow[j-1],s.pressure[j-1])+source(n,p,v[mm[k][j]],v[pp[k][j]]));
            for(std::size_t j=0;j<last;++j)r[row++]=v[mm[k][j]]-kk[k][j+1]*v[pp[k][j]]+ee[k][j+1]*v[pp[k][j+1]]-
                s.mass_flow[j+1]+kk[k][j+1]*s.pressure[j+1]-ee[k][j+1]*s.pressure[j]+.5*dt*(source(n,p,s.mass_flow[j+1],s.pressure[j+1])+source(n,p,v[mm[k][j]],v[pp[k][j]]));
        }
        check(row==dim,"full reference dimensions");return r;
    };
    bool solved=false;
    for(int it=0;it<18;++it) {
        const auto r=residual(x);if(r.lpNorm<Eigen::Infinity>()<2e-10) {solved=true;break;}
        Eigen::MatrixXd jac(dim,dim);
        for(int j=0;j<dim;++j) {const double h=j<np?.25:1e-5;auto xp=x,xm=x;xp[j]+=h;xm[j]-=h;jac.col(j)=(residual(xp)-residual(xm))/(2*h);}
        x+=jac.fullPivLu().solve(-r);
    }
    check(solved,"full reference Newton convergence");auto next=old;
    for(std::size_t k=0;k<old.size();++k)for(std::size_t j=0;j<old[k].pressure.size();++j) {next[k].pressure[j]=x[pp[k][j]];next[k].mass_flow[j]=x[mm[k][j]];}
    return next;
}
Network loop(bool nonlinear) {
    auto n=base(4,nonlinear);n.nodes={{"a",Kind::Pressure,5e6,{{0,2,1000},{5e6,5.02e6,5.02e6}},0},{"b",Kind::Demand,4.95e6,{{0,2,1000},{0,2,2}},200},{"c",Kind::Demand,5.01e6,flat(0),50}};n.pipes.clear();
    auto add=[&](const char* id,const char* a,const char* b,double length,int cells) {Pipe p;p.id=id;p.start=a;p.end=b;p.length=length;p.diameter=.6;p.reaches=cells;p.friction=.02;n.pipes.push_back(p);};
    add("ab","a","b",500,4);add("bc","b","c",600,1);add("ca","c","a",700,5);add("parallel","a","b",550,3);return n;
}
void independent_storage(const Network& n,const std::vector<State>& old,const Solver& solver,double dt) {
    long double mass=0,flux=0,crossed=0,nonlinear=0,foot=0;
    for(std::size_t k=0;k<old.size();++k) {
        const auto& a=old[k];const auto& b=solver.state()[k];
        for(std::size_t j=0;j+1<a.pressure.size();++j) {
            const auto l=material(n,a.pressure[j]),r=material(n,a.pressure[j+1]);
            const double dpl=b.pressure[j]-a.pressure[j],dpr=b.pressure[j+1]-a.pressure[j+1];
            const double drl=material(n,b.pressure[j]).density-l.density,drr=material(n,b.pressure[j+1]).density-r.density;
            mass+=.5*a.area*a.dx*(drl+drr);
            flux+=.5*dt*(a.mass_flow[j]+b.mass_flow[j]-a.mass_flow[j+1]-b.mass_flow[j+1]);
            crossed-=.25*dt*dt*(source(n,n.pipes[k],b.mass_flow[j+1],b.pressure[j+1])-source(n,n.pipes[k],b.mass_flow[j],b.pressure[j])-source(n,n.pipes[k],a.mass_flow[j+1],a.pressure[j+1])+source(n,n.pipes[k],a.mass_flow[j],a.pressure[j]));
            nonlinear+=.5*a.area*a.dx*(drl-l.drho_dp*dpl+drr-r.drho_dp*dpr);
            foot+=.25*a.area*a.dx*(l.drho_dp-r.drho_dp)*(dpl-dpr);
        }
    }
    maximum_storage_residual=std::max(maximum_storage_residual,std::abs(double(mass-flux-crossed-nonlinear-foot)));
    near(double(mass-flux-crossed-nonlinear-foot),0,1e-7,"independent gravity storage identity");
    near(solver.diagnostics().crossed_source_correction,double(crossed),1e-9,"combined source storage diagnostic");
    near(solver.diagnostics().physical_mass_residual,double(mass-flux),1e-7,"physical storage diagnostic");
    near(solver.diagnostics().nonlinear_density_correction,double(nonlinear),1e-8,"nonlinear storage diagnostic");
    near(solver.diagnostics().variable_foot_correction,double(foot),1e-9,"foot storage diagnostic");
}
}
int main() {try {
    for(bool nonlinear:{false,true})for(int cells:{1,8})for(double cfl:{.25,1.,2.,10.}) {
        auto n=base(cells,nonlinear);discrete_initial(n);Solver s(n);const auto old=s.state();const double dt=cfl*old[0].dx/old[0].speed;
        for(int j=0;j<20;++j)s.step(dt);same(old,s.state(),1e-5,2e-8);check(s.diagnostics().max_abs_corrected_mass_residual<1e-7,"inclined rest storage");
    }
    {
        double previous=0;for(int cells:{4,8,16,32}) {auto n=base(cells);n.nodes[1].elevation=500;discrete_initial(n);const double b2=material(n,5e6).isothermal_speed_squared;
            const double exact=5e6*std::exp(-n.options.gravity*500/b2),error=std::abs(n.nodes.back().initial_pressure-exact);
            if(previous)check(previous/error>3.99&&previous/error<4.01,"hydrostatic spatial order two");previous=error;std::cout<<"hydrostatic cells="<<cells<<" endpoint_error_Pa="<<error<<"\n";
        }
    }
    for(bool nonlinear:{false,true}) {
        auto n=loop(nonlinear);Solver s(n);auto ref=s.state();double t=0;
        for(double dt:{.13,.8,.05,.37}) {const auto old=s.state();ref=full_step(n,ref,t,dt);s.step(dt);same(s.state(),ref);independent_storage(n,old,s,dt);t+=dt;}
        auto rev=n;for(auto& p:rev.pipes){std::swap(p.start,p.end);p.initial_mass_flow=-p.initial_mass_flow;std::reverse(p.initial_pressures.begin(),p.initial_pressures.end());}
        Solver reverse(rev);reverse.step(1.35);
        Solver forward(n);forward.step(1.35);
        for(std::size_t k=0;k<forward.state().size();++k)for(std::size_t j=0;j<forward.state()[k].pressure.size();++j) {const auto r=forward.state()[k].pressure.size()-1-j;near(forward.state()[k].pressure[j],reverse.state()[k].pressure[r],5e-6,"gravity orientation pressure");near(forward.state()[k].mass_flow[j],-reverse.state()[k].mass_flow[r],1e-8,"gravity orientation flow");}
    }
    for(bool nonlinear:{false,true})for(auto model:{FrictionModel::Fixed,FrictionModel::Colebrook})for(double flow:{-20.,20.}) {
        auto n=base(8,nonlinear,flow);n.pipes[0].friction=.02;n.pipes[0].friction_model=model;n.pipes[0].roughness=5e-6;n.pipes[0].efficiency=.8;discrete_initial(n);Solver steady(n);const auto old=steady.state();steady.run();same(steady.state(),old,1e-5,2e-8);
        n.nodes[0].boundary={{0,2,1000},{5e6,5.02e6,5.02e6}};n.nodes[1].boundary={{0,1,1000},{flow,1.2*flow,1.2*flow}};Solver transient(n);auto ref=transient.state();double t=0;
        for(double dt:{.2,.4,.1}) {const auto previous=transient.state();ref=full_step(n,ref,t,dt);transient.step(dt);same(transient.state(),ref);independent_storage(n,previous,transient,dt);t+=dt;}
    }
    {
        auto n=loop(false);n.options.gas_constant=8.314;Solver ideal(n);n.eos=table(n,false);Solver tab(n);ideal.step(.4);tab.step(.4);same(ideal.state(),tab.state());
        auto shifted=n;for(auto& node:shifted.nodes)node.elevation+=1234;Solver datum(shifted);datum.step(.4);same(tab.state(),datum.state(),0,0);
        n=loop(true);n.options.include_gravity=false;auto no_elevation=n;for(auto& node:no_elevation.nodes)node.elevation=0;Solver a(n),b(no_elevation);a.step(.4);b.step(.4);same(a.state(),b.state(),0,0);
        auto flat_on=no_elevation;flat_on.options.include_gravity=true;Solver c(flat_on);c.step(.4);same(b.state(),c.state(),0,0);
    }
    {
        auto n=base(8,true);discrete_initial(n);n.nodes[1].boundary={{0,.1,1000},{0,1e7,1e7}};Solver s(n);const auto before=s.state();const auto mass=s.diagnostics().gas_mass;
        rejects([&]{s.step(.1);},"gravity EOS-bound failure");same(s.state(),before,0,0);near(s.diagnostics().time,0,0,"gravity failure time rollback");near(s.diagnostics().gas_mass,mass,0,"gravity failure mass rollback");
        n=base();n.options.gravity=-1;rejects([&]{Solver fail(n);},"negative gravity rejected");n=base();n.nodes[1].elevation=2000;rejects([&]{Solver fail(n);},"impossible pipe elevation rejected");
    }
    std::cout<<"maximum comparison differences: pressure_Pa="<<maximum_pressure_difference<<" flow_kg_s="<<maximum_flow_difference<<" storage_identity_kg="<<maximum_storage_residual<<"\n";
    std::cout<<"gas gravity: "<<checks<<" checks passed\n";return 0;
}catch(const std::exception& e){std::cerr<<"gas gravity after "<<checks<<" checks: "<<e.what()<<"\n";return 1;}}
