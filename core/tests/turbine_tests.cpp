#include "v50/turbine.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace v50;
constexpr double pi=3.1415926535897932384626433832795;
int checks=0;
void check(bool yes,const std::string& why) {++checks;if(!yes) throw std::runtime_error(why);}
void near(double got,double expected,double tolerance,const std::string& why) {
    check(std::isfinite(got)&&std::abs(got-expected)<=tolerance,why+": got "+std::to_string(got)+", expected "+std::to_string(expected));
}
template<class F> void rejected(F f,const std::string& why) {bool yes=false;try {f();} catch(const std::exception&) {yes=true;}check(yes,why);}
// A bilinear polynomial sampled onto a nonuniform grid is an independent
// exact reference for interpolation, including the gate-major storage order.
double discharge(double n,double y) {return .02+.0002*n+.01*y+.0001*n*y;}
double torque(double n,double y) {return .0002+.000002*n+.0001*y+.0000003*n*y;}
Turbine fixture() {
    Turbine t;t.id=17;t.upstream_node=101;t.downstream_node=205;t.runner_diameter=1.4;
    t.inlet_area=.2;t.outlet_area=.4;t.inertia=2;t.initial_omega=10;t.initial_flow=.2;
    t.opening={{0,1},{.65,.65}};t.electrical_torque={{0,1},{1,1}};
    t.map.speed_factors={10,30,70};t.map.openings={0,.25,.5,1};
    for(double y:t.map.openings) for(double n:t.map.speed_factors) {
        t.map.discharge_factors.push_back(y==0?0:discharge(n,y));
        t.map.torque_factors.push_back(y==0?0:torque(n,y));
    }
    return t;
}
}
int main() {
    try {
        {
            TurbineSeries s{{0,.2,.21,1},{1,1,.3,.3}};
            near(s.at(.1),1,0,"constant interval");near(s.at(.205),.65,2e-15,"linear ramp");near(s.at(1),.3,1e-15,"final sample");
            rejected([&]{s.at(-.001);},"time before range");rejected([&]{s.at(1.001);},"time after range");
            rejected([&]{s.at(std::numeric_limits<double>::quiet_NaN());},"nonfinite boundary time");
        }
        auto t=fixture();validate_turbine(t,1);
        for(double n:{15.,37.,65.}) for(double y:{.3,.65,.9}) {
            const double h=25,rho=997,g=9.81,omega=n*std::sqrt(h)/(60/(2*pi)*t.runner_diameter);
            const auto e=evaluate_turbine(t,h,omega,y,rho,g);
            near(e.unit_speed,n,2e-14,"rpm unit-speed convention");
            near(e.flow,discharge(n,y)*t.runner_diameter*t.runner_diameter*std::sqrt(h),2e-15,"bilinear discharge polynomial");
            near(e.torque,torque(n,y)*rho*std::pow(t.runner_diameter,3)*h,2e-12,"bilinear torque polynomial and density normalization");
            const double dh=1e-4,dw=1e-5;
            const auto hp=evaluate_turbine(t,h+dh,omega,y,rho,g),hm=evaluate_turbine(t,h-dh,omega,y,rho,g);
            const auto wp=evaluate_turbine(t,h,omega+dw,y,rho,g),wm=evaluate_turbine(t,h,omega-dw,y,rho,g);
            near(e.dflow_dhead,(hp.flow-hm.flow)/(2*dh),1e-11,"head-to-flow derivative central difference");
            near(e.dflow_domega,(wp.flow-wm.flow)/(2*dw),1e-10,"speed-to-flow derivative central difference");
            near(e.dtorque_dhead,(hp.torque-hm.torque)/(2*dh),1e-8,"head-to-torque derivative central difference");
            near(e.dtorque_domega,(wp.torque-wm.torque)/(2*dw),1e-8,"speed-to-torque derivative central difference");
            check(e.torque*omega<rho*g*e.flow*h,"synthetic generating map is passive");
        }
        {
            const double hu=120,hd=20,q=.5,g=9.81;
            const double expected=hu+std::pow(q/t.inlet_area,2)/(2*g)-hd-std::pow(q/t.outlet_area,2)/(2*g);
            near(turbine_total_head(t,hu,hd,q,g),expected,2e-14,"flange kinetic-head correction");
            t.outlet_area=t.inlet_area;near(turbine_total_head(t,hu,hd,q,g),100,0,"equal-area piezometric difference");
        }
        {
            t=fixture();const auto closed=evaluate_turbine(t,25,1e6,0,997,9.81);
            near(closed.flow,0,0,"ideal closed-gate zero flow");near(closed.torque,0,0,"ideal closed-gate zero hydraulic torque");
            near(closed.dflow_dhead,0,0,"closed-gate derivative");near(closed.dtorque_domega,0,0,"closed-gate derivative");
            // Deliberately outside the speed table: closed-gate assumption skips it.
            rejected([&]{evaluate_turbine(t,25,1e6,.5,997,9.81);},"open-gate speed extrapolation rejected");
            t.map.openings.back()=.9;rejected([&]{evaluate_turbine(t,25,10,1,997,9.81);},"gate extrapolation rejected");
        }
        {
            // Both speed-column endpoints have efficiency 0.9, but the
            // interpolated middle has efficiency 1.2: checking corners is insufficient.
            t=fixture();t.runner_diameter=1;t.map.speed_factors={1,3};t.map.openings={0,1};
            const double c=.9*9.81*60/(2*pi);
            t.map.discharge_factors={0,0,1,1};t.map.torque_factors={0,0,c,c/3};
            validate_turbine(t,1);
            rejected([&]{evaluate_turbine(t,25,2*5/(60/(2*pi)),1,997,9.81);},"interpolated non-passive map rejected");
        }
        {
            auto bad=fixture();bad.inertia=0;rejected([&]{validate_turbine(bad,1);},"zero inertia");
            bad=fixture();bad.initial_omega=0;rejected([&]{validate_turbine(bad,1);},"zero initial speed");
            bad=fixture();bad.inlet_area=0;rejected([&]{validate_turbine(bad,1);},"zero flange area");
            bad=fixture();bad.initial_flow=-1;rejected([&]{validate_turbine(bad,1);},"reverse initial flow");
            bad=fixture();bad.map.speed_factors[1]=bad.map.speed_factors[0];rejected([&]{validate_turbine(bad,1);},"duplicate speed axis");
            bad=fixture();bad.map.torque_factors.pop_back();rejected([&]{validate_turbine(bad,1);},"incomplete map");
            bad=fixture();bad.map.discharge_factors[0]=1;rejected([&]{validate_turbine(bad,1);},"nonzero closed-gate map row");
            bad=fixture();bad.opening.times={0,.5};rejected([&]{validate_turbine(bad,1);},"incomplete gate coverage");
            bad=fixture();bad.opening.times={0,0};rejected([&]{validate_turbine(bad,1);},"duplicate gate time");
            bad=fixture();bad.electrical_torque.values[1]=-1;rejected([&]{validate_turbine(bad,1);},"negative resisting load");
            bad=fixture();bad.map.torque_factors.back()=std::numeric_limits<double>::quiet_NaN();rejected([&]{validate_turbine(bad,1);},"nonfinite map data");
            t=fixture();rejected([&]{evaluate_turbine(t,0,10,.5,997,9.81);},"nonpositive operating head");
            rejected([&]{evaluate_turbine(t,25,-1,.5,997,9.81);},"reverse operating speed");
            rejected([&]{evaluate_turbine(t,25,10,.5,0,9.81);},"nonpositive density");
            rejected([&]{evaluate_turbine(t,25,10,.5,997,0);},"nonpositive gravity");
        }
        std::cout<<"Turbine maps: "<<checks<<" checks passed\n";return 0;
    } catch(const std::exception& e) {std::cerr<<"Turbine maps failed after "<<checks<<" checks: "<<e.what()<<"\n";return 1;}
}
