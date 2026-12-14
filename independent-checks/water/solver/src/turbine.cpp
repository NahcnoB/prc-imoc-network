#include "v50/turbine.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace v50 {
namespace {
constexpr double pi=3.1415926535897932384626433832795;
void check(bool ok,const std::string& why) {
    if(!ok) throw std::domain_error("Turbine: "+why);
}
void axis(const std::vector<double>& x,const std::string& name) {
    check(x.size()>=2,name+" needs at least two points");
    for(std::size_t i=0;i<x.size();++i)
        check(std::isfinite(x[i])&&(i==0||x[i]>x[i-1]),name+" must be finite and strictly increasing");
}
void series(const TurbineSeries& s,double duration,const std::string& name,double maximum) {
    check(!s.times.empty()&&s.times.size()==s.values.size(),name+" has missing times/values");
    for(std::size_t i=0;i<s.times.size();++i) {
        check(std::isfinite(s.times[i])&&(i==0||s.times[i]>s.times[i-1]),name+" times must increase strictly");
        check(std::isfinite(s.values[i])&&s.values[i]>=0&&s.values[i]<=maximum,name+" value outside supported range");
    }
    check(s.times.front()<=0&&s.times.back()>=duration,name+" must cover the complete simulation interval");
}
std::size_t interval(const std::vector<double>& grid,double x) {
    check(grid.size()>=2&&std::isfinite(x)&&x>=grid.front()&&x<=grid.back(),"operating point outside supplied table; extrapolation is disabled");
    const auto p=std::upper_bound(grid.begin(),grid.end(),x);
    return p==grid.end()?grid.size()-2:std::size_t(p-grid.begin()-1);
}
struct Value {double value=0,derivative=0;};
Value interpolate(const TurbineMap& m,const std::vector<double>& values,double speed,double gate) {
    const auto i=interval(m.speed_factors,speed),j=interval(m.openings,gate),n=m.speed_factors.size();
    check(values.size()==n*m.openings.size(),"incomplete performance table");
    const double dx=m.speed_factors[i+1]-m.speed_factors[i],dy=m.openings[j+1]-m.openings[j];
    check(dx>0&&dy>0,"invalid performance table axes");
    const double a=(speed-m.speed_factors[i])/dx,b=(gate-m.openings[j])/dy;
    const double left=(1-b)*values[j*n+i]+b*values[(j+1)*n+i];
    const double right=(1-b)*values[j*n+i+1]+b*values[(j+1)*n+i+1];
    return {(1-a)*left+a*right,(right-left)/dx};
}
}
double TurbineSeries::at(double time) const {
    check(!times.empty()&&times.size()==values.size()&&std::isfinite(time),"invalid boundary time series");
    check(time>=times.front()&&time<=times.back(),"boundary time outside supplied data");
    if(times.size()==1) return values.front();
    const auto i=interval(times,time);
    const double f=(time-times[i])/(times[i+1]-times[i]);
    const double value=values[i]+f*(values[i+1]-values[i]);
    check(std::isfinite(value),"non-finite interpolated boundary");
    return value;
}
void validate_turbine(const Turbine& t,double duration) {
    check(std::isfinite(duration)&&duration>=0,"invalid duration");
    check(t.id>0&&t.upstream_node>0&&t.downstream_node>0&&t.upstream_node!=t.downstream_node,"invalid ID or endpoints");
    for(double v:{t.runner_diameter,t.inlet_area,t.outlet_area,t.inertia,t.initial_omega})
        check(std::isfinite(v)&&v>0,"diameter, flange areas, inertia and initial speed must be positive");
    check(std::isfinite(t.initial_flow)&&t.initial_flow>=0,"initial flow must be nonnegative");
    check(std::isfinite(t.viscous_drag)&&t.viscous_drag>=0,"rotational drag must be nonnegative");
    series(t.opening,duration,"gate",1);
    series(t.electrical_torque,duration,"electrical torque",INFINITY);
    axis(t.map.speed_factors,"n11 axis");axis(t.map.openings,"gate axis");
    check(t.map.speed_factors.front()>=0,"n11 axis must be nonnegative");
    check(t.map.openings.front()==0&&t.map.openings.back()<=1,"gate table must include zero and lie in [0,1]");
    const auto count=t.map.speed_factors.size()*t.map.openings.size();
    check(t.map.discharge_factors.size()==count&&t.map.torque_factors.size()==count,"incomplete turbine map");
    for(std::size_t i=0;i<count;++i) {
        const double q=t.map.discharge_factors[i],tau=t.map.torque_factors[i];
        check(std::isfinite(q)&&q>=0&&std::isfinite(tau)&&tau>=0,"only nonnegative generating-quadrant map values are supported");
        if(i<t.map.speed_factors.size()) check(q==0&&tau==0,"closed-gate row must have zero flow and hydraulic torque");
    }
    for(double y:t.opening.values) check(y<=t.map.openings.back(),"prescribed gate exceeds map extent");
}
TurbineEvaluation evaluate_turbine(const Turbine& t,double h,double omega,double gate,double rho,double g) {
    check(std::isfinite(h)&&h>0&&std::isfinite(omega)&&omega>0,"total head and forward speed must be positive");
    check(std::isfinite(gate)&&gate>=0&&gate<=1,"gate must lie in [0,1]");
    check(std::isfinite(rho)&&rho>0&&std::isfinite(g)&&g>0&&std::isfinite(t.runner_diameter)&&t.runner_diameter>0,"invalid fluid or runner properties");
    const double d=t.runner_diameter,root=std::sqrt(h),c=60/(2*pi),speed=c*omega*d/root;
    TurbineEvaluation e;e.head=h;e.unit_speed=speed;
    if(gate==0) return e;
    const auto q=interpolate(t.map,t.map.discharge_factors,speed,gate);
    const auto tau=interpolate(t.map,t.map.torque_factors,speed,gate);
    check(std::isfinite(q.value)&&q.value>=0&&std::isfinite(tau.value)&&tau.value>=0,"map interpolation left generating quadrant");
    e.flow=d*d*root*q.value;e.torque=rho*d*d*d*h*tau.value;
    e.dflow_dhead=d*d*(q.value-speed*q.derivative)/(2*root);
    e.dflow_domega=c*d*d*d*q.derivative;
    e.dtorque_dhead=rho*d*d*d*(tau.value-.5*speed*tau.derivative);
    e.dtorque_domega=rho*c*d*d*d*d*root*tau.derivative;
    const double hydraulic=rho*g*e.flow*h,shaft=e.torque*omega;
    check(std::isfinite(hydraulic)&&std::isfinite(shaft)&&shaft<=hydraulic+1e-10*std::max(1.,hydraulic),"interpolated map produces more shaft power than hydraulic input");
    for(double v:{e.unit_speed,e.flow,e.torque,e.dflow_dhead,e.dflow_domega,e.dtorque_dhead,e.dtorque_domega})
        check(std::isfinite(v),"non-finite map evaluation");
    return e;
}
double turbine_total_head(const Turbine& t,double hu,double hd,double q,double g) {
    check(std::isfinite(hu)&&std::isfinite(hd)&&std::isfinite(q)&&std::isfinite(g)&&g>0,"non-finite head/flow or invalid gravity");
    check(std::isfinite(t.inlet_area)&&t.inlet_area>0&&std::isfinite(t.outlet_area)&&t.outlet_area>0,"invalid flange areas");
    const double h=hu-hd+q*q/(2*g)*(1/(t.inlet_area*t.inlet_area)-1/(t.outlet_area*t.outlet_area));
    check(std::isfinite(h),"non-finite total head");return h;
}
}
