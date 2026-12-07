#include "v50/physics.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
int checks=0;
void check(bool ok,const std::string& msg) {++checks;if(!ok) throw std::runtime_error(msg);}
void near(double value,double expected,double tolerance,const std::string& msg) {
    check(std::isfinite(value) && std::abs(value-expected)<=tolerance,msg+": got "+std::to_string(value)+", expected "+std::to_string(expected));
}
}
int main() {
    using namespace v50;
    try {
        near(darcy_factor(0,0),0,0,"rest friction");
        near(darcy_factor(1000,0),.064,1e-15,"laminar Darcy factor");
        const double f=darcy_factor(1e5,.0002);
        near(1/std::sqrt(f)+2*std::log10(.0002/3.7+2.51/(1e5*std::sqrt(f))),0,1e-12,"Colebrook residual");
        near(darcy_factor(-1e5,.0002),f,0,"reversed Reynolds sign");
        for(double r:{0.,1e-20,2.,1e12}) for(double dh:{-20.,-1e-12,0.,1e-12,20.}) {
            const double q=resistance_flow(dh,10,r);
            near(10*q+r*q*std::abs(q),dh,2e-13,"signed resistance residual");
        }
        Valve valve;valve.start_time=1;valve.closing_time=2;
        for(int i=0;i<=20;++i) valve.opening.push_back(1-i/20.0);
        near(valve_opening(valve,1),1,0,"valve start endpoint");
        near(valve_opening(valve,2.9),.05,1e-14,"valve remains open through final table interval");
        near(valve_opening(valve,3),0,0,"valve exact closing time");
        check(valve_opening(valve,2.999)>0,"valve may not close early");
        valve.closing_time=0;near(valve_opening(valve,1),0,0,"instantaneous valve closure");

        near(zielke_acceleration({},.001,.01,1e-6),0,0,"Zielke initially steady");
        near(zielke_acceleration({0,0,0},.001,.01,1e-6),0,0,"Zielke rest history");
        const double positive=zielke_acceleration({.1},.001,.01,1e-6);
        check(positive>0,"Zielke accelerating flow sign");
        near(zielke_acceleration({-.1},.001,.01,1e-6),-positive,1e-14,"Zielke reversal sign");
        // Constant acceleration over the same physical duration: exact
        // integration of kernel bins is invariant under time subdivision.
        near(zielke_acceleration({.025,.025,.025,.025},.00025,.01,1e-6),positive,1e-12,
             "Zielke singular-bin time refinement");
        // Independent integration after tau=s*s removes the singularity.
        const double taumax=4*1e-6*.001/(.01*.01),limit=std::sqrt(taumax);
        double integral=0; constexpr int nquad=20000;
        for(int i=0;i<nquad;++i) {double s=(i+.5)*limit/nquad;integral+=2*s*zielke_weight(s*s)*limit/nquad;}
        near(positive,16*1e-6/(.01*.01)*.1*integral/taumax,2e-12,"Zielke singular bin quadrature");
        near(brunone_acceleration(0,0,0,.01,1000,0),0,0,"Brunone rest preservation");
        near(brunone_acceleration(1,1,-.01,.1,1000,1e5,.1),1,1e-15,"Brunone convective sign in forward flow");
        near(brunone_acceleration(-1,-1,.01,.1,1000,1e5,.1),-1,1e-15,"Brunone convective sign in reverse flow");

        auto s=solve_storage(2,20,0,0,0,-10,.1,.5,true);
        near(s.head,10,1e-14,"single phase head");near(s.volume,0,0,"single phase no cavity");
        s=solve_storage(2,-30,0,0,0,-10,.1,.5,true);
        near(s.head,-10,0,"cavity vapor head");near(s.volume,.5,1e-14,"cavity inception mass");
        s=solve_storage(2,-30,0,s.volume,s.rate,-10,.1,.5,true);
        near(s.volume,1.5,1e-14,"existing cavity growth");
        s=solve_storage(2,0,0,.1,-20,-10,.1,.5,true);
        near(s.volume,0,0,"cavity collapse nonnegative volume");
        check(s.head>=-10,"cavity collapse pressure above vapor");
        near(.1+.1*.5*(-20+s.rate),0,1e-14,"cavity collapse discrete mass conservation");
        s=solve_storage(2,-30,0,0,0,-10,.1,.5,false);
        near(s.head,-15,1e-14,"disabled cavitation remains single phase");
        s=solve_storage(2,30,0,0,0,-10,.1,.5,true,.01,0);
        near(2*s.head-30+s.leak,0,2e-14,"leak coupled continuity");
        check(s.leak>0 && s.head<15,"leak reduces positive pressure");
        s=solve_storage(2,-10,0,0,0,-10,.1,.5,true,.01,0);
        near(s.leak,0,0,"external leakage suppresses inflow under vacuum");

        Pump pump;pump.rated_head=10;pump.rated_flow=1;pump.rated_rpm=1000;
        pump.efficiency=.8;pump.inertia=100;
        pump.head_curve.assign(72,.5);pump.torque_curve.assign(72,.5);
        auto ps=solve_pump(pump,0,1000,1,.005,.01,.01,1000,9.81);
        const double expected=10/(1000+std::sqrt(1000*1000-100));
        near(ps.flow,expected,3e-13,"constant pump root");
        near(1000*ps.flow,ps.head_gain,3e-10,"constant pump MOC residual");
        const auto fixed_head=solve_pump(pump,20,0,1,.7,.01,.01,1000,9.81);
        near(fixed_head.flow,std::sqrt(3.0),1e-10,"pump fixed-head root with two active cavities");
        near(fixed_head.head_gain,20,1e-9,"pump fixed-head head residual");
        pump.scenario=3;pump.ramp_time=1;
        ps=solve_pump(pump,0,1000,0,0,.01,0,1000,9.81);
        near(ps.flow,0,0,"pump start at rest");near(ps.alpha,0,0,"pump initial speed");
        ps=solve_pump(pump,0,1000,0,0,.01,.5,1000,9.81);
        near(ps.alpha,.5,0,"pump prescribed startup speed");
        pump.scenario=2;
        ps=solve_pump(pump,0,1000,1,expected,.1,.1,1000,9.81);
        check(ps.alpha<1 && ps.alpha>0,"pump trip deceleration");
        near(1000*ps.flow,ps.head_gain,3e-10,"pump trip hydraulic residual");
        const double omega=pump.rated_rpm*2*pi/60;
        const double torque=1000*9.81*pump.rated_flow*pump.rated_head/(pump.efficiency*omega);
        near(pump.inertia*omega*(ps.alpha-1)/.1+
             torque*.25*(1+expected*expected+ps.alpha*ps.alpha+ps.flow*ps.flow),0,2e-7,"pump trip rotor torque residual");
        pump.scenario=1;pump.check_valve=1;
        ps=solve_pump(pump,20,1000,1,expected,.1,.1,1000,9.81);
        check(ps.check_closed,"ideal pump check closes");near(ps.flow,0,0,"check prohibits reverse flow");
        pump.scenario=2;
        ps=solve_pump(pump,20,1000,1,0,.1,.1,1000,9.81);
        check(ps.check_closed && ps.alpha>0 && ps.alpha<1,"closed check does not instantaneously stop rotor");
        // Traverse the formerly truncated 270..360 degree quadrant.
        pump.check_valve=0;
        ps=solve_pump(pump,0,1000,-.1,.00005,0,.1,1000,9.81);
        check(ps.alpha<0 && ps.flow>0,"full Suter curve supports reverse-rotation positive-flow quadrant");
        pump.head_curve.resize(55);pump.torque_curve.resize(55);
        bool rejected=false;
        try {(void)solve_pump(pump,0,1000,-.1,.00005,0,.1,1000,9.81);} catch(const std::exception&) {rejected=true;}
        check(rejected,"incomplete pump curve is rejected outside domain");
        std::cout<<"physics_tests: "<<checks<<" checks passed\n";
        return 0;
    } catch(const std::exception& e) {std::cerr<<"physics_tests FAILED: "<<e.what()<<'\n';return 1;}
}
