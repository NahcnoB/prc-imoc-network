#include "v50/gas_properties.hpp"
#include "v50/gas.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace v50::gas {
namespace {
void require(bool yes,const char* why) {if(!yes)throw std::invalid_argument(std::string("gas EOS: ")+why);}
bool positive(double x) {return std::isfinite(x)&&x>0;}
void validate(const EosMetadata& m) {
    require(!m.identifier.empty()&&!m.provider.empty()&&!m.provenance.empty(),"identifier, provider and provenance must be explicit");
    require(positive(m.temperature_k)&&positive(m.molar_mass_kg_mol),"temperature and molar mass must be positive SI values");
}
double finite(long double v) {
    const double result=static_cast<double>(v);
    require(std::isfinite(result),"evaluation exceeds finite floating-point range");
    return result;
}
double endpoint(double h0,double h1,double d0,double d1) {
    const long double value=((2.L*h0+h1)*d0-static_cast<long double>(h0)*d1)/(static_cast<long double>(h0)+h1);
    // Standard shape-preserving PCHIP endpoint rule. With strictly increasing
    // data all secants have the same sign, so no opposite-sign 3*d0 branch.
    return value<=0 ? 0 : finite(value);
}
}
IsothermalEOS IsothermalEOS::ideal(EosMetadata metadata) {
    validate(metadata);IsothermalEOS e;e.metadata_=std::move(metadata);e.ideal_=true;
    e.susceptibility_=e.metadata_.molar_mass_kg_mol/(universal_gas_constant*e.metadata_.temperature_k);
    require(positive(e.susceptibility_)&&positive(1/e.susceptibility_),"ideal density derivative is unresolved");
    return e;
}
IsothermalEOS IsothermalEOS::tabulated(EosMetadata metadata,std::vector<double> p,std::vector<double> rho) {
    validate(metadata);
    require(p.size()>=2&&p.size()==rho.size(),"table needs equal pressure/density arrays with at least two points");
    for(std::size_t i=0;i<p.size();++i) {
        require(positive(p[i])&&positive(rho[i]),"table pressure and density must be finite and positive");
        require(i==0||(p[i]>p[i-1]&&rho[i]>rho[i-1]),"pressure and density must both increase strictly");
    }
    const auto n=p.size();std::vector<double> h(n-1),delta(n-1),m(n);
    for(std::size_t i=0;i+1<n;++i) {
        h[i]=p[i+1]-p[i];delta[i]=(rho[i+1]-rho[i])/h[i];
        require(positive(h[i])&&positive(delta[i]),"table secant is unresolved");
    }
    if(n==2) m[0]=m[1]=delta[0];
    else {
        m.front()=endpoint(h[0],h[1],delta[0],delta[1]);
        m.back()=endpoint(h[n-2],h[n-3],delta[n-2],delta[n-3]);
        for(std::size_t i=1;i+1<n;++i) {
            const long double w1=2.L*h[i]+h[i-1],w2=h[i]+2.L*h[i-1];
            m[i]=finite((w1+w2)/(w1/delta[i-1]+w2/delta[i]));
        }
    }
    IsothermalEOS e;e.metadata_=std::move(metadata);e.pressure_=std::move(p);e.density_=std::move(rho);
    for(std::size_t i=0;i+1<n;++i) {
        const long double change=static_cast<long double>(e.density_[i+1])-e.density_[i];
        const long double left=static_cast<long double>(h[i])*m[i],right=static_cast<long double>(h[i])*m[i+1];
        Segment s{e.density_[i],finite(left),finite(3*change-2*left-right),finite(-2*change+left+right)};
        // The derivative is quadratic: inspect its endpoints and possible
        // interior minimum, not just sampled values. No flat susceptibility.
        long double minimum=std::min(static_cast<long double>(s.b),s.b+2.L*s.c+3.L*s.d);
        if(s.d>0) {
            const long double t=-static_cast<long double>(s.c)/(3.L*s.d);
            if(t>0&&t<1) minimum=std::min(minimum,s.b+2.L*s.c*t+3.L*s.d*t*t);
        }
        require(minimum>0&&positive(finite(minimum/h[i]))&&positive(finite(h[i]/minimum)),
                "PCHIP has nonpositive or unresolved density derivative; refine the table");
        e.segments_.push_back(s);
    }
    return e;
}
double IsothermalEOS::pressure_min() const {return ideal_?0:pressure_.front();}
double IsothermalEOS::pressure_max() const {return ideal_?std::numeric_limits<double>::infinity():pressure_.back();}
void IsothermalEOS::check_pressure(double p) const {
    require(positive(p),"absolute pressure must be finite and positive");
    require(ideal_||(p>=pressure_.front()&&p<=pressure_.back()),"pressure is outside the density table; extrapolation is forbidden");
}
std::size_t IsothermalEOS::segment(double p) const {
    auto it=std::upper_bound(pressure_.begin(),pressure_.end(),p);
    return std::min(static_cast<std::size_t>(it-pressure_.begin()-1),segments_.size()-1);
}
EosPoint IsothermalEOS::evaluate(double p) const {
    check_pressure(p);double rho=0,derivative=0;
    if(ideal_) {rho=finite(static_cast<long double>(susceptibility_)*p);derivative=susceptibility_;}
    else {
        const auto i=segment(p);const auto& s=segments_[i];
        const long double h=pressure_[i+1]-pressure_[i],t=(static_cast<long double>(p)-pressure_[i])/h;
        rho=finite(s.a+t*(s.b+t*(s.c+t*s.d)));
        // Exact knot interpolation avoids losing the last-bit density at an endpoint.
        if(p==pressure_[i])rho=density_[i];
        if(p==pressure_[i+1])rho=density_[i+1];
        derivative=finite((s.b+t*(2.L*s.c+t*3.L*s.d))/h);
    }
    require(positive(rho)&&positive(derivative)&&positive(1/derivative),"density or isothermal susceptibility is unresolved");
    return {rho,derivative,1/derivative};
}
long double IsothermalEOS::interval_quantity(double p0,double p1,bool integral) const {
    check_pressure(p0);check_pressure(p1);
    if(p0==p1)return 0;
    if(p1<p0)return -interval_quantity(p1,p0,integral);
    if(ideal_)return static_cast<long double>(susceptibility_)*(p1-p0)*(integral?.5L*(static_cast<long double>(p0)+p1):1.L);
    long double result=0;auto i=segment(p0);
    while(p0<p1) {
        const double end=std::min(p1,pressure_[i+1]);const auto& s=segments_[i];
        const long double h=pressure_[i+1]-pressure_[i];
        const long double t0=(static_cast<long double>(p0)-pressure_[i])/h,t1=(static_cast<long double>(end)-pressure_[i])/h;
        const long double sum=t0+t1,square=t0*t0+t0*t1+t1*t1;
        const long double cubic=(t0+t1)*(t0*t0+t1*t1);
        if(integral)result+=(static_cast<long double>(end)-p0)*(s.a+s.b*sum/2.L+s.c*square/3.L+s.d*cubic/4.L);
        else result+=((static_cast<long double>(end)-p0)/h)*(s.b+s.c*sum+s.d*square);
        p0=end;++i;
    }
    return result;
}
double IsothermalEOS::density_integral(double p0,double p1) const {return finite(interval_quantity(p0,p1,true));}
double IsothermalEOS::density_change(double p0,double p1) const {return finite(interval_quantity(p0,p1,false));}
DarcySource fixed_darcy_source(const IsothermalEOS& e,double p,double m,double diameter,double area,double f) {
    require(std::isfinite(m)&&positive(diameter)&&positive(area)&&std::isfinite(f)&&f>=0,"invalid fixed Darcy source arguments");
    const auto s=e.evaluate(p);
    const long double c=static_cast<long double>(f)/(2.L*diameter*area*s.density);
    const long double value=c*m*std::abs(m);
    return {finite(value),finite(2.L*c*std::abs(m)),finite(-value*s.drho_dp/s.density)};
}
}
