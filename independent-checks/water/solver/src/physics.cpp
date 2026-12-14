#include "v50/physics.hpp"
#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>

namespace v50 {
namespace {
void require(bool value,const char* message) {if(!value) throw std::invalid_argument(message);}
double finite(double x) {
    if(!std::isfinite(x)) throw std::runtime_error("Non-finite value in hydraulic boundary solve");
    return x;
}
template<class F> double bisect(F f,double lo,double hi,double flo,double fhi,double ftol=1e-11) {
    if(std::abs(flo)<=ftol) return lo;
    if(std::abs(fhi)<=ftol) return hi;
    require(std::signbit(flo)!=std::signbit(fhi),"Root is not bracketed");
    for(int i=0;i<100;++i) {
        const double mid=lo+(hi-lo)/2, fm=finite(f(mid));
        if(std::abs(fm)<=ftol || mid==lo || mid==hi) return mid;
        if(std::signbit(fm)==std::signbit(flo)) {lo=mid;flo=fm;} else {hi=mid;fhi=fm;}
    }
    throw std::runtime_error("Hydraulic root solve did not converge");
}
constexpr std::array<double,6> zielke_m{.282095,-1.25,1.057855,.9375,.396696,-.351563};
constexpr std::array<double,5> zielke_n{26.3744,70.8493,135.0198,218.9216,322.5544};
double weight_integral(double lo,double hi) {
    if(hi<=lo) return 0;
    if(lo<.02 && hi>.02) return weight_integral(lo,.02)+weight_integral(.02,hi);
    double result=0;
    if(hi<=.02) {
        for(std::size_t j=0;j<zielke_m.size();++j) {
            const double power=(static_cast<double>(j)+1)/2;
            result+=zielke_m[j]*(std::pow(hi,power)-std::pow(lo,power))/power;
        }
    } else {
        for(double n:zielke_n) result+=std::exp(-n*lo)*(-std::expm1(-n*(hi-lo)))/n;
    }
    return result;
}
double curve_value(const std::vector<double>& curve,double alpha,double v) {
    require(curve.size()>=2 && curve.size()<=73,"Suter curve needs 2..73 samples at 5 degree intervals");
    double deg=std::atan2(alpha,v)*180/pi;
    if(deg<0) deg+=360;
    const double index=deg/5;
    const auto left=static_cast<std::size_t>(std::floor(index));
    const bool periodic=curve.size()>=72;
    if(!periodic && index>static_cast<double>(curve.size()-1)+1e-12)
        throw std::domain_error("Operating angle is outside supplied Suter curve; full 0..355 degree data required for four-quadrant operation");
    if(left>=curve.size()-1) {
        if(!periodic) return curve.back();
        if(left==71) return finite(curve[71]+(index-71)*(curve[0]-curve[71]));
    }
    return finite(curve[left]+(index-static_cast<double>(left))*(curve[left+1]-curve[left]));
}
double pump_head(const Pump& p,double alpha,double q) {
    const double v=q/p.rated_flow;
    if(alpha==0 && v==0) return 0;
    return p.rated_head*(alpha*alpha+v*v)*curve_value(p.head_curve,alpha,v);
}
double pump_beta(const Pump& p,double alpha,double q) {
    const double v=q/p.rated_flow;
    if(alpha==0 && v==0) return 0;
    return (alpha*alpha+v*v)*curve_value(p.torque_curve,alpha,v);
}
PumpSolution hydraulic_pump(const Pump& p,double dh,double B,double alpha,double old_q) {
    const double h0=pump_head(p,alpha,0);
    const bool check=(p.check_valve==1 || p.check_valve==4);
    if(check && h0<=dh) return {0,alpha,h0,true};
    auto residual=[&](double q){return dh+B*q-pump_head(p,alpha,q);};
    const double tolerance=2e-11*std::max({1.0,std::abs(dh),p.rated_head});
    const double old_r=residual(old_q);
    if(std::abs(old_r)<=tolerance && (!check || old_q>=0))
        return {old_q,alpha,pump_head(p,alpha,old_q),false};
    // Resolve possible multiple four-quadrant intersections by continuation
    // from the preceding discharge; never extrapolate a missing angle.
    double extent=std::max({p.rated_flow,std::abs(old_q),B>0?std::abs(dh)/B:0.0,1e-12});
    for(int expand=0;expand<12;++expand,extent*=2) {
        std::vector<double> samples{0,old_q};
        for(int i=0;i<=128;++i) samples.push_back(-extent+2*extent*i/128);
        std::sort(samples.begin(),samples.end());
        double best=0,best_distance=std::numeric_limits<double>::infinity();
        bool previous_valid=false; double previous_q=0,previous_r=0;
        for(double q:samples) {
            if(check && q<0) continue;
            double r;
            try {r=residual(q);} catch(const std::domain_error&) {previous_valid=false;continue;}
            double candidate=0; bool found=false;
            if(std::abs(r)<=tolerance) {candidate=q;found=true;}
            else if(previous_valid && std::signbit(r)!=std::signbit(previous_r)) {
                candidate=bisect(residual,previous_q,q,previous_r,r,tolerance);found=true;
            }
            if(found && std::abs(candidate-old_q)<best_distance) {
                best=candidate;best_distance=std::abs(candidate-old_q);
            }
            previous_q=q;previous_r=r;previous_valid=true;
        }
        if(std::isfinite(best_distance)) return {best,alpha,pump_head(p,alpha,best),false};
    }
    throw std::runtime_error("Pump hydraulic residual has no bracketed root in supplied curve domain");
}
}

double darcy_factor(double reynolds,double roughness) {
    require(std::isfinite(reynolds) && std::isfinite(roughness) && roughness>=0 && roughness<1,
            "Invalid Reynolds number or relative roughness");
    const double re=std::abs(reynolds);
    if(re==0) return 0; // Friction acceleration is zero; avoid 0/0 at rest.
    if(re<=2300) return 64/re;
    auto turbulent=[&](double r) {
        double y=-1.8*std::log10(std::pow(roughness/3.7,1.11)+6.9/r);
        for(int i=0;i<30;++i) {
            const double term=roughness/3.7+2.51*y/r;
            const double f=y+2*std::log10(term);
            const double dy=f/(1+2*(2.51/r)/(std::log(10.0)*term));
            y-=dy;
            if(std::abs(dy)<1e-13) break;
        }
        return 1/(y*y);
    };
    if(re<4000) {
        const double blend=(re-2300)/1700;
        return (1-blend)*64/2300+blend*turbulent(4000);
    }
    return turbulent(re);
}

double valve_opening(const Valve& v,double time) {
    require(v.closing_time>=0 && std::isfinite(time),"Invalid valve closure time");
    if(time<v.start_time) return 1;
    if(v.closing_time==0 || time>=v.start_time+v.closing_time) return 0;
    const double x=std::clamp((time-v.start_time)/v.closing_time,0.0,1.0);
    if(v.closure_exponent>0) return std::pow(1-x,v.closure_exponent);
    if(v.opening.empty()) return 1-x;
    require(v.opening.size()>=2,"Valve opening table needs both endpoints");
    require(std::abs(v.opening.front()-1)<1e-10 && std::abs(v.opening.back())<1e-10,
            "Valve opening table endpoints must be 1 and 0");
    for(std::size_t i=0;i<v.opening.size();++i)
        require(std::isfinite(v.opening[i]) && v.opening[i]>=0 && v.opening[i]<=1 &&
                (i==0 || v.opening[i]<=v.opening[i-1]),"Valve opening table must be monotone in [0,1]");
    const double f=x*static_cast<double>(v.opening.size()-1);
    const auto i=static_cast<std::size_t>(std::floor(f));
    return v.opening[i]+(f-static_cast<double>(i))*(v.opening[i+1]-v.opening[i]);
}

double resistance_flow(double dh,double B,double resistance) {
    require(std::isfinite(dh) && std::isfinite(B) && B>0 && std::isfinite(resistance) && resistance>=0,
            "Invalid resistance-flow coefficients");
    if(resistance==0) return dh/B;
    // Rationalized quadratic avoids cancellation as resistance tends to zero.
    const double mag=std::abs(dh);
    const double root=std::hypot(B,2*std::sqrt(resistance)*std::sqrt(mag));
    return std::copysign((mag/(.5*B+.5*root)),dh);
}

double zielke_weight(double tau) {
    require(std::isfinite(tau) && tau>=0,"Zielke time must be nonnegative");
    if(tau==0) return std::numeric_limits<double>::infinity();
    double result=0;
    if(tau<=.02) {
        for(std::size_t j=0;j<zielke_m.size();++j)
            result+=zielke_m[j]*std::pow(tau,(static_cast<double>(j)-1)/2);
    } else for(double n:zielke_n) result+=std::exp(-n*tau);
    return result;
}

double zielke_acceleration(const std::vector<double>& changes,double dt,double d,double nu) {
    require(dt>0 && d>0 && nu>0,"Zielke convolution requires positive dt, diameter and viscosity");
    const double dtau=4*nu*dt/(d*d);
    double integral=0;
    // The last entry is the most recent interval's velocity increment. Linear
    // velocity within each bin permits exact integration of the fitted kernel.
    for(std::size_t age=0;age<changes.size();++age) {
        const double change=changes[changes.size()-age-1];
        integral+=change*weight_integral(static_cast<double>(age)*dtau,
                           static_cast<double>(age+1)*dtau)/dtau;
    }
    return finite(16*nu/(d*d)*integral);
}

double brunone_acceleration(double u,double old_u,double gradient,double dt,double a,double re,double k) {
    require(dt>0 && a>0,"Brunone source requires positive dt and wave speed");
    if(k<0) {
        re=std::abs(re);
        const double c=re<=2300?.00476:7.41/std::pow(re,std::log10(14.3/std::pow(re,.05)));
        k=.5*std::sqrt(c);
    }
    require(std::isfinite(k) && k>=0,"Invalid Brunone coefficient");
    const double sign=(u>0)-(u<0);
    return finite(k*((u-old_u)/dt+a*sign*std::abs(gradient)));
}

StorageSolution solve_storage(double A,double C,double demand,double old_volume,double old_rate,
    double hv,double dt,double weight,bool cavitation,double cd_area,double elevation,double g) {
    require(A>0 && dt>0 && old_volume>=0 && weight>0 && weight<=1 && cd_area>=0 && g>0,
            "Invalid storage-boundary coefficient");
    auto leakage=[&](double head) {return cd_area*std::sqrt(2*g*std::max(head-elevation,0.0));};
    auto rate=[&](double head) {return A*head-C+demand+leakage(head);};
    auto head_at_rate=[&](double target) {
        // Solve A*(H-z)+CdA*sqrt(2g*max(H-z,0)) = C-demand+target-A*z.
        const double available=C-demand+target-A*elevation;
        if(available<=0 || cd_area==0) return (C-demand+target)/A;
        const double b=cd_area*std::sqrt(2*g);
        const double y=2*available/(b+std::hypot(b,2*std::sqrt(A*available)));
        return elevation+y*y;
    };
    if(!cavitation) {
        const double h=head_at_rate(0);
        return {h,0,0,leakage(h)};
    }
    const double rv=rate(hv);
    const double vv=old_volume+dt*((1-weight)*old_rate+weight*rv);
    if(vv>0) return {hv,vv,rv,leakage(hv)};
    // Collapse at nonnegative volume without discarding liquid mass: impose
    // the flow imbalance required to consume exactly the preceding cavity.
    const double target=(-old_volume/dt-(1-weight)*old_rate)/weight;
    const double h=std::max(hv,head_at_rate(target));
    return {h,0,rate(h),leakage(h)};
}

PumpSolution solve_pump(const Pump& p,double dh,double B,double old_alpha,double old_flow,
                        double dt,double time,double rho,double g) {
    require(std::isfinite(B) && B>=0 && std::isfinite(dh) &&
            std::isfinite(old_alpha) && std::isfinite(old_flow) && std::isfinite(time) &&
            std::isfinite(dt) && dt>=0 && p.rated_flow>0 && p.rated_head>0 && p.rated_rpm>0 &&
            p.efficiency>0 && p.efficiency<=1 && rho>0 && g>0,"Invalid pump parameters");
    if(p.scenario==1) return hydraulic_pump(p,dh,B,1,old_flow);
    if(p.scenario==3) {
        require(p.ramp_time>0,"Pump start-up requires positive ramp time");
        return hydraulic_pump(p,dh,B,std::clamp(time/p.ramp_time,0.0,1.0),old_flow);
    }
    require(p.scenario==2,"Pump scenario must be 1 (constant), 2 (trip), or 3 (start)");
    require(p.inertia>0,"Pump trip requires SI moment of inertia > 0 kg m^2");
    require(p.torque_curve.size()>=2,"Pump trip requires a Suter torque curve");
    if(dt==0) return hydraulic_pump(p,dh,B,old_alpha,old_flow);
    const double omega=p.rated_rpm*2*pi/60;
    const double rated_torque=rho*g*p.rated_flow*p.rated_head/(p.efficiency*omega);
    const double factor=dt*rated_torque/(2*p.inertia*omega);
    const double old_beta=pump_beta(p,old_alpha,old_flow);
    auto residual=[&](double alpha) {
        auto h=hydraulic_pump(p,dh,B,alpha,old_flow);
        return alpha-old_alpha+factor*(old_beta+pump_beta(p,alpha,h.flow));
    };
    const double r0=residual(old_alpha);
    if(std::abs(r0)<1e-12) return hydraulic_pump(p,dh,B,old_alpha,old_flow);
    // Explicit finite search bounds prevent an unconstrained Newton update
    // from silently diverging in a multi-valued characteristic region.
    const double bound=16*std::max(1.0,std::abs(old_alpha));
    double radius=.05*std::max(1.0,std::abs(old_alpha));
    for(int expand=0;expand<10;++expand,radius*=2) {
        const double lo=std::max(-bound,old_alpha-radius),hi=std::min(bound,old_alpha+radius);
        double prev=lo,fr=0; bool valid=false;
        double best=0,best_dist=std::numeric_limits<double>::infinity();
        for(int i=0;i<=32;++i) {
            const double alpha=lo+(hi-lo)*i/32;
            double f;
            try {f=residual(alpha);} catch(const std::runtime_error&) {valid=false;continue;}
            double root=0; bool found=false;
            if(std::abs(f)<=1e-12) {root=alpha;found=true;}
            else if(valid && std::signbit(f)!=std::signbit(fr)) {
                root=bisect(residual,prev,alpha,fr,f,1e-12);found=true;
            }
            if(found && std::abs(root-old_alpha)<best_dist) {best=root;best_dist=std::abs(root-old_alpha);}
            prev=alpha;fr=f;valid=true;
        }
        if(std::isfinite(best_dist)) {
            if(std::abs(residual(best))>1e-8) throw std::runtime_error("Pump rotor residual exceeds tolerance");
            return hydraulic_pump(p,dh,B,best,old_flow);
        }
        if(lo==-bound && hi==bound) break;
    }
    throw std::runtime_error("Pump trip rotor equation has no root within bounded speed and supplied curve domain; reduce dt or check data");
}
}
