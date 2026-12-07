#include "v50/gas_properties.hpp"
#include "v50/gas.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>

namespace {
using namespace v50::gas;
int checks=0;
void check(bool ok,const char* why) {++checks;if(!ok)throw std::runtime_error(why);}
void near(double actual,double expected,double tol,const char* why) {
    if(!std::isfinite(actual)||std::abs(actual-expected)>tol)
        std::cerr<<why<<": actual="<<actual<<", expected="<<expected<<", tolerance="<<tol<<'\n';
    check(std::isfinite(actual)&&std::abs(actual-expected)<=tol,why);
}
template<class F> void rejected(F f,const char* why) {bool yes=false;try {f();}catch(const std::exception&){yes=true;}check(yes,why);}
EosMetadata metadata(double molar=.017) {
    return {"synthetic-test-law","independent analytic function","gas_properties_tests.cpp; not experimental data",283.15,molar,"fixed synthetic composition"};
}
double rho(double p) {return 10+1e-5*p+2e-13*p*p+1e-20*p*p*p;}
double derivative(double p) {return 1e-5+4e-13*p+3e-20*p*p;}
long double primitive(long double p) {return 10*p+1e-5L*p*p/2+2e-13L*p*p*p/3+1e-20L*p*p*p*p/4;}
IsothermalEOS table(int cells) {
    std::vector<double> p,r;
    for(int i=0;i<=cells;++i) {p.push_back(1e6+8e6*i/cells);r.push_back(rho(p.back()));}
    return IsothermalEOS::tabulated(metadata(),p,r);
}
void ideal_limit() {
    for(double mass:{.017,.00201588}) {
        const auto ideal=IsothermalEOS::ideal(metadata(mass));
        const double chi=mass/(universal_gas_constant*283.15);
        const std::vector<double> p{1.2e6,1.8e6,3e6,5.4e6,8.8e6};std::vector<double> r;
        for(double x:p)r.push_back(chi*x);
        const auto tab=IsothermalEOS::tabulated(metadata(mass),p,r);
        check(ideal.is_ideal()&&!tab.is_ideal(),"model selection");
        check(tab.metadata().provider==metadata().provider,"metadata retained");
        check(tab.pressure_min()==p.front()&&tab.pressure_max()==p.back(),"table bounds retained");
        for(int i=0;i<=400;++i) {
            const double x=p.front()+(p.back()-p.front())*i/400;
            const auto a=ideal.evaluate(x),b=tab.evaluate(x);
            near(a.density,chi*x,1e-13,"ideal density");
            near(b.density,a.density,4e-13,"PCHIP ideal limit density");
            near(b.drho_dp,chi,2e-19,"PCHIP ideal limit derivative");
            near(b.isothermal_speed_squared,1/chi,2e-8,"PCHIP ideal limit wave speed");
        }
        for(const auto& ab:std::vector<std::array<double,2>>{{2.3e6,7.1e6},{7.1e6,2.3e6},{3e6,3e6},{5e6,std::nextafter(5e6,6e6)}}) {
            const double expected=static_cast<double>(chi*(static_cast<long double>(ab[1])-ab[0])*(static_cast<long double>(ab[0])+ab[1])/2);
            near(ideal.density_integral(ab[0],ab[1]),expected,2e-15*std::max(std::abs(expected),1e-10),"ideal integral including narrow interval");
            near(tab.density_integral(ab[0],ab[1]),expected,4e-15*std::max(std::abs(expected),1e-10),"table ideal integral");
            const double change=chi*(ab[1]-ab[0]);
            near(tab.density_change(ab[0],ab[1]),change,3e-15*std::max(std::abs(change),1e-20),"stable ideal density difference");
        }
    }
}
void analytic_convergence() {
    std::array<double,3> previous{};
    for(int n:{16,32,64,128}) {
        const auto e=table(n);std::array<double,3> error{};
        double last=0;
        for(int i=0;i<=4000;++i) {
            const double p=1e6+8e6*i/4000;const auto v=e.evaluate(p);
            check(v.density>last||i==0,"positive monotone interpolated density");last=v.density;
            check(v.drho_dp>0&&v.isothermal_speed_squared>0,"positive compressibility and cT squared");
            near(v.drho_dp*v.isothermal_speed_squared,1,3e-16,"density derivative and cT consistency");
            error[0]=std::max(error[0],std::abs(v.density-rho(p)));
            error[1]=std::max(error[1],std::abs(v.drho_dp-derivative(p)));
            error[2]=std::max(error[2],std::abs(e.density_integral(1e6,p)-static_cast<double>(primitive(p)-primitive(1e6L))));
        }
        const double p0=1.123e6,p1=8.765e6,mid=4.31e6;
        near(e.density_integral(p0,p1),e.density_integral(p0,mid)+e.density_integral(mid,p1),4e-7,"integral additivity across knots");
        near(e.density_integral(p1,p0),-e.density_integral(p0,p1),0,"signed integral reversal");
        const double change=e.density_change(p0,p1);
        near(change,e.evaluate(p1).density-e.evaluate(p0).density,4e-14,"density difference across knots");
        if(n>16) {
            check(error[0]<previous[0]/5,"nonlinear density at least third-order convergence");
            check(error[1]<previous[1]/3.4,"nonlinear density derivative second-order convergence");
            check(error[2]<previous[2]/5,"nonlinear integral convergence");
        }
        std::cout<<"nonlinear table N="<<n<<" errors rho="<<error[0]<<", drho_dp="<<error[1]<<", integral="<<error[2]<<'\n';
        previous=error;
    }
    // The interpolant's analytic derivative and integral must also agree with
    // independent finite differences at pressures unrelated to table knots.
    const auto e=table(32);
    for(double p:{1.234567e6,3.141592e6,7.012345e6,8.876543e6}) {
        near((e.evaluate(p+2).density-e.evaluate(p-2).density)/4,e.evaluate(p).drho_dp,3e-15,"finite difference interpolant derivative");
        near(e.density_integral(p-2,p+2)/4,e.evaluate(p).density,4e-12,"small-interval integral of nonlinear interpolant");
    }
}
void guards_and_sources() {
    const auto e=table(16);const double inf=std::numeric_limits<double>::infinity(),nan=std::numeric_limits<double>::quiet_NaN();
    for(double p:{0.,-1.,inf,nan,999999.,9000001.})rejected([&]{e.evaluate(p);},"invalid/out-of-range pressure");
    rejected([&]{e.density_integral(1e6,9.1e6);},"integral cannot extrapolate");
    rejected([&]{e.density_change(1e6,0);},"density change cannot use nonpositive p");
    rejected([]{auto m=metadata();m.identifier.clear();IsothermalEOS::ideal(m);},"identifier required");
    rejected([]{auto m=metadata();m.provider.clear();IsothermalEOS::ideal(m);},"provider required");
    rejected([]{auto m=metadata();m.provenance.clear();IsothermalEOS::ideal(m);},"provenance required");
    rejected([]{auto m=metadata();m.temperature_k=0;IsothermalEOS::ideal(m);},"temperature required");
    rejected([]{auto m=metadata();m.molar_mass_kg_mol=-1;IsothermalEOS::ideal(m);},"molar mass required");
    for(auto pair:std::vector<std::pair<std::vector<double>,std::vector<double>>>{{{},{}},{{1},{1}},{{1,2},{1}},{{1,1},{1,2}},{{2,1},{1,2}},{{1,2},{2,2}},{{1,2},{2,1}},{{1,2},{-1,2}},{{1,2},{1,nan}},{{1,inf},{1,2}},{{1,2,3},{1,2,10}}})
        rejected([&]{IsothermalEOS::tabulated(metadata(),pair.first,pair.second);},"invalid table or zero PCHIP endpoint susceptibility");
    // A nonuniform, strongly varying but admissible table stays monotone.
    auto varied=IsothermalEOS::tabulated(metadata(),{1.,2.,4.,8.},{1.,2.,3.,4.});
    for(int i=0;i<=400;++i)check(varied.evaluate(1+7.*i/400).drho_dp>0,"nonuniform table positive derivative");
    for(double m:{-20.,0.,20.}) {
        const double p=5.123456e6;const auto s=fixed_darcy_source(e,p,m,.6,.28,.013);
        near(s.value,.013*m*std::abs(m)/(2*.6*.28*e.evaluate(p).density),1e-15,"fixed Darcy source physical rho");
        near((fixed_darcy_source(e,p,m+1e-3,.6,.28,.013).value-fixed_darcy_source(e,p,m-1e-3,.6,.28,.013).value)/.002,s.d_mass_flow,m==0?1e-6:1e-10,"source flow derivative independent difference");
        near((fixed_darcy_source(e,p+1,m,.6,.28,.013).value-fixed_darcy_source(e,p-1,m,.6,.28,.013).value)/2,s.d_pressure,1e-15,"source pressure derivative independent difference");
        near(fixed_darcy_source(e,p,-m,.6,.28,.013).value,-s.value,0,"source orientation symmetry");
    }
    rejected([&]{fixed_darcy_source(e,5e6,1,0,.3,.01);},"source diameter guard");
    rejected([&]{fixed_darcy_source(e,5e6,nan,.6,.3,.01);},"source flow guard");
    rejected([&]{fixed_darcy_source(e,5e6,1,.6,.3,-.01);},"source friction guard");
}
void variable_eos_storage_identity() {
    // Two independent characteristic endpoint solves with prescribed new p.
    // A scalar bisection solves the actual nonlinear source equation; no
    // production quadratic inverse or network/Schur assembly is used here.
    std::mt19937_64 rng(712031);std::uniform_real_distribution<double> uniform(0,1);
    double maximum_eos=0,maximum_foot=0,maximum_remainder=0;
    for(bool ideal:{false,true}) {
        const auto e=ideal?IsothermalEOS::ideal(metadata()):table(64);
        for(int sample=0;sample<100;++sample) {
            const double A=.2+.5*uniform(rng),dx=300+700*uniform(rng),dt=.5+20*uniform(rng),D=std::sqrt(4*A/3.14159265358979323846),f=sample%2?.012:0;
            const std::array<double,2> p{4.3e6+1e6*uniform(rng),5.3e6+1e6*uniform(rng)};
            const std::array<double,2> pn{p[0]+3000*(uniform(rng)-.5),p[1]+3000*(uniform(rng)-.5)},oldM{20*(uniform(rng)-.5),20*(uniform(rng)-.5)};
            std::array<double,2> chi,k,l,oldS,newM,newS,dp;
            for(int j=0;j<2;++j) {
                chi[j]=e.evaluate(p[j]).drho_dp;k[j]=.5*(A*dt/dx+A*dx*chi[j]/dt);l[j]=.5*(A*dt/dx-A*dx*chi[j]/dt);
                oldS[j]=fixed_darcy_source(e,p[j],oldM[j],D,A,f).value;dp[j]=pn[j]-p[j];
            }
            std::array<double,2> rhs{
                -k[1]*p[1]+l[1]*p[0]+oldM[1]-.5*dt*oldS[1]+k[1]*pn[0]-l[1]*pn[1],
                 k[0]*p[0]-l[0]*p[1]+oldM[0]-.5*dt*oldS[0]-k[0]*pn[1]+l[0]*pn[0]};
            for(int j=0;j<2;++j) {
                double lo=-std::abs(rhs[j]),hi=std::abs(rhs[j]);
                for(int it=0;it<100;++it) {
                    const double mid=.5*(lo+hi),g=mid+.5*dt*fixed_darcy_source(e,pn[j],mid,D,A,f).value;
                    if(g<rhs[j])lo=mid;else hi=mid;
                }
                newM[j]=.5*(lo+hi);newS[j]=fixed_darcy_source(e,pn[j],newM[j],D,A,f).value;
                near(newM[j]+.5*dt*newS[j],rhs[j],1e-9,"independent scalar characteristic residual");
            }
            const double delta_mass=.5*A*dx*(e.density_change(p[0],pn[0])+e.density_change(p[1],pn[1]));
            const double flux=.5*dt*(oldM[0]-oldM[1]+newM[0]-newM[1]);
            const double cross=-.25*dt*dt*((newS[1]-newS[0])-(oldS[1]-oldS[0]));
            const double nonlinear=.5*A*dx*((e.density_change(p[0],pn[0])-chi[0]*dp[0])+(e.density_change(p[1],pn[1])-chi[1]*dp[1]));
            const double foot=.25*A*dx*(chi[0]-chi[1])*(dp[0]-dp[1]);
            const double remainder=delta_mass-flux-cross-nonlinear-foot;
            near(remainder,0,2e-8,"variable-EOS PRC storage identity independent cell solve");
            if(ideal) {near(nonlinear,0,1e-11,"ideal limit nonlinear storage term");near(foot,0,0,"ideal limit foot term");}
            else {maximum_eos=std::max(maximum_eos,std::abs(nonlinear));maximum_foot=std::max(maximum_foot,std::abs(foot));}
            maximum_remainder=std::max(maximum_remainder,std::abs(remainder));
        }
    }
    check(maximum_eos>1e-5&&maximum_foot>1e-3,"nonlinear and variable-foot defects are exercised");
    std::cout<<"variable EOS storage: max E="<<maximum_eos<<", max V="<<maximum_foot<<", max identity remainder="<<maximum_remainder<<" kg\n";
}
}
int main() {
    try {ideal_limit();analytic_convergence();guards_and_sources();variable_eos_storage_identity();
        std::cout<<"gas property tests passed ("<<checks<<" checks)\n";return 0;
    }catch(const std::exception& e){std::cerr<<"gas property test failure after "<<checks<<" checks: "<<e.what()<<'\n';return 1;}
}
