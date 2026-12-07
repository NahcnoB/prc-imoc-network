#include "v50/model.hpp"
#include "v50/physics.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace v50;
int checks=0;
void check(bool value,const std::string& message) {
    ++checks;if(!value) throw std::runtime_error(message);
}
void near(double value,double expected,double tolerance,const std::string& message) {
    check(std::isfinite(value)&&std::abs(value-expected)<=tolerance,
          message+": got "+std::to_string(value)+", expected "+std::to_string(expected));
}
Node reservoir(int id,double head) {Node n;n.id=id;n.kind=NodeKind::Reservoir;n.reservoir_head=head;return n;}
Node valve(int id,double outlet,double tc=0) {
    Node n;n.id=id;n.kind=NodeKind::Valve;n.valve.outlet_head=outlet;
    n.valve.closing_time=tc;n.valve.closure_exponent=1;return n;
}
void pipe(Network& n,int id,int start,int end,double length,double speed,double h1,double h2,double flow) {
    Pipe p;p.id=id;p.start_node=start;p.end_node=end;p.length=length;p.wave_speed=speed;
    p.diameter=.1;p.initial_head_start=h1;p.initial_head_end=h2;p.initial_flow=flow;p.friction_flag=0;
    n.pipes.push_back(p);
    for(auto& node:n.nodes) {if(node.id==start) node.starts.push_back(id);if(node.id==end) node.ends.push_back(id);}
}
Network single(double head,double velocity,double duration=.41) {
    Network n;n.options.duration=duration;n.options.reaches=10;n.options.dt=.01;
    n.options.friction=Friction::Fixed;n.options.cavitation=Cavitation::None;
    n.nodes={reservoir(10,head),valve(90,head)};
    pipe(n,101,10,90,100,1000,head,head,velocity*pi*.1*.1/4);return n;
}
void joukowsky_and_series() {
    const auto n=single(100,.2);Solver a(n);
    const double dh=1000*.2/n.options.gravity;
    for(int i=1;i<=41;++i) {
        a.step(.01);
        const double sign=(i<=20||i==41)?1:-1;
        near(a.state()[0].h.back(),100+sign*dh,3e-10,"Joukowsky pressure and reservoir reflection");
        near(a.state()[0].q_right.back(),0,1e-15,"closed terminal valve flow");
        near(a.state()[0].h.front(),100,1e-12,"reservoir fixed head");
    }
    auto series=n;series.pipes.clear();
    Node middle;middle.id=50;series.nodes={reservoir(10,100),middle,valve(90,100)};
    const double q=n.pipes[0].initial_flow;
    pipe(series,201,10,50,50,1000,100,100,q);pipe(series,202,50,90,50,1000,100,100,q);
    Solver whole(n),split(series);
    for(int i=0;i<41;++i) {
        whole.step(.01);split.step(.01);
        for(std::size_t j=0;j<whole.state()[0].h.size();++j) {
            const auto k=j<=5?0:1;const auto local=j<=5?j:j-5;
            near(split.state()[k].h[local],whole.state()[0].h[j],3e-10,"two series pipes equal one pipe head");
            near(split.state()[k].q_left[local],whole.state()[0].q_left[j],1e-13,"two series pipes equal one pipe flow");
        }
        near(split.state()[0].h.back(),split.state()[1].h.front(),1e-12,"series junction pressure continuity");
        near(split.state()[0].q_right.back(),split.state()[1].q_left.front(),1e-13,"series junction mass continuity");
    }
}
void junction_and_leak() {
    Network n;n.options.duration=.4;n.options.dt=.01;n.options.reaches=10;
    n.options.friction=Friction::Fixed;n.options.cavitation=Cavitation::None;
    Node j;j.id=2;n.nodes={reservoir(1,100),j,valve(3,100),reservoir(4,100)};
    pipe(n,1,1,2,100,1000,100,100,.002);
    pipe(n,2,2,3,100,1000,100,100,.001);
    pipe(n,3,2,4,100,1000,100,100,.001);
    auto leaky=n;leaky.leaks.push_back({1,.5,1e-5,.6});Solver a(n),b(leaky);
    for(int i=0;i<40;++i) {
        a.step(.01);b.step(.01);
        const auto& s=b.state();
        near(s[0].q_right.back()-s[1].q_left.front()-s[2].q_left.front(),0,1e-13,"Y junction mass continuity");
        near(s[0].h.back(),s[1].h.front(),1e-12,"Y junction equal pressure");
        near(s[1].h.front(),s[2].h.front(),1e-12,"Y junction third pressure");
        const double leak=.6e-5*std::sqrt(2*n.options.gravity*std::max(s[0].h[5],0.0));
        near(s[0].q_left[5]-s[0].q_right[5],leak,1e-13,"interior leak continuity and pressure law");
        if(i==0) check(s[0].h[5]<a.state()[0].h[5],"leak must lower local pressure");
    }
    check(b.diagnostics().max_junction_residual<1e-12,"reported junction residual");
}
void valve_cavity_cycle() {
    for(double weight:{.5,1.0}) {
    auto n=single(20,1,2);n.options.cavitation=Cavitation::DVCM;n.options.cavity_weight=weight;
    n.nodes.back().elevation=5;
    Solver a(n);bool seen_cavity=false,seen_collapse=false;
    double old_volume=0,old_rate=0;
    for(int i=0;i<200;++i) {
        a.step(.01);const auto& s=a.state()[0];
        for(std::size_t j=0;j<s.h.size();++j) {
            check(s.h[j]>=n.options.vapor_head+s.z[j]-1e-8,"DVCM minimum vapor head");
            check(s.cavity[j]>=0,"DVCM nonnegative volume");
            if(s.cavity[j]>1e-14) near(s.h[j],n.options.vapor_head+s.z[j],1e-8,"active cavity vapor-pressure complementarity");
        }
        const double volume=s.cavity.back(),rate=s.cavity_rate.back();
        near(volume,old_volume+.01*((1-n.options.cavity_weight)*old_rate+n.options.cavity_weight*rate),1e-12,"valve cavity discrete volume balance");
        near(rate,s.q_right.back()-s.q_left.back(),1e-13,"valve cavity liquid imbalance");
        if(volume>1e-12) seen_cavity=true;
        if(seen_cavity&&old_volume>1e-12&&volume<1e-14) seen_collapse=true;
        old_volume=volume;old_rate=rate;
    }
    check(seen_cavity,"valve must develop a cavity after pressure-wave reflection");
    check(seen_collapse,"valve cavity must collapse within observation window");
    }
}
Network pump_case(int scenario,bool upstream_pipe) {
    Network n;n.options.duration=.1;n.options.dt=.005;n.options.friction=Friction::Fixed;
    n.options.cavitation=Cavitation::None;
    Node p;p.id=2;p.kind=NodeKind::Pump;p.pump.scenario=scenario;p.pump.rated_flow=.01;
    p.pump.rated_head=10;p.pump.rated_rpm=1000;p.pump.efficiency=.8;p.pump.inertia=100;
    p.pump.suction_head=50;p.pump.ramp_time=.1;p.pump.head_curve.assign(72,.5);p.pump.torque_curve.assign(72,.5);
    const double q=scenario==3?0:.005,down=scenario==3?50:56.25;
    n.nodes={p,reservoir(3,down)};
    if(upstream_pipe) {n.nodes.push_back(reservoir(1,50));pipe(n,11,1,2,100,1000,50,50,q);}
    pipe(n,12,2,3,100,1000,down,down,q);return n;
}
void pump_boundaries() {
    for(bool upstream:{false,true}) for(int scenario:{1,2,3}) {
        auto n=pump_case(scenario,upstream);Solver a(n);double last_alpha=scenario==3?0:1;
        for(int step=1;step<=20;++step) {
            a.step(.005);const auto& d=a.state().back();
            const double hu=upstream?a.state().front().h.back():50;
            const double q=d.q_left.front(),gain=d.h.front()-hu;
            if(upstream) near(a.state().front().q_right.back(),q,1e-13,"pump inlet and outlet flow continuity");
            const double alpha2=2*gain/10-(q/.01)*(q/.01);
            check(alpha2>=-1e-10,"pump head relation yields nonnegative speed squared");
            const double alpha=std::sqrt(std::max(alpha2,0.0));
            if(scenario==1) {
                near(q,.005,1e-12,"constant pump preserves initial operating point");
                near(gain,6.25,1e-9,"constant pump head jump");
            } else if(scenario==3) near(alpha,step*.05,2e-8,"startup applies speed at new time endpoint");
            else {check(alpha<last_alpha,"tripped pump speed declines");check(alpha>.9,"small-time trip remains on positive-speed branch");}
            last_alpha=alpha;
        }
    }
}
void brunone_rest() {
    Network n;n.options.duration=.1;n.options.dt=.001;n.options.friction=Friction::Brunone;
    n.options.cavitation=Cavitation::None;n.nodes={reservoir(1,100),reservoir(2,100)};
    n.nodes.front().elevation=20;n.nodes.back().elevation=50;
    pipe(n,1,1,2,100,1000,100,100,0);Solver a(n);a.run();
    for(double h:a.state()[0].h) near(h,100,1e-11,"Brunone hydrostatic rest head");
    for(double q:a.state()[0].q_right) near(q,0,1e-14,"Brunone hydrostatic rest flow");
}
double smooth_wave_error(int reaches) {
    Network n;n.options.duration=.25;n.options.reaches=reaches;n.options.friction=Friction::Fixed;
    n.options.cavitation=Cavitation::None;n.nodes={reservoir(1,10),valve(2,0,.5)};
    n.nodes[1].valve.closure_exponent=2;pipe(n,1,1,2,100,100,10,10,.001);
    Solver a(n);const double dt=.5*a.state()[0].dx/100;
    const int steps=static_cast<int>(std::lround(.25/dt));for(int i=0;i<steps;++i) a.step(dt);
    const auto& s=a.state()[0];double error=0;
    const double c=10+s.B*.001,r0=10/(.001*.001);
    for(std::size_t j=0;j<s.h.size();++j) {
        const double lag=.25-(100-j*s.dx)/100;
        double exact=10;
        if(lag>0) {const double opening=std::pow(1-lag/.5,2);exact=c-s.B*resistance_flow(c,s.B,r0/(opening*opening));}
        error+=std::abs(s.h[j]-exact);
    }
    return error/s.h.size();
}
void smooth_wave_refinement() {
    const double e20=smooth_wave_error(20),e40=smooth_wave_error(40),e80=smooth_wave_error(80);
    check(e20>0&&e40<.8*e20&&e80<.8*e40,"spatial MOC smooth backward wave converges at fixed CFL 0.5");
    std::cout<<"Smooth-wave mean absolute errors, N=20/40/80: "<<e20<<", "<<e40<<", "<<e80<<" m\n";
}
}
int main() {
    try {
        joukowsky_and_series();junction_and_leak();valve_cavity_cycle();pump_boundaries();brunone_rest();smooth_wave_refinement();
        std::cout<<"solver_tests: "<<checks<<" checks passed\n";return 0;
    } catch(const std::exception& e) {std::cerr<<"solver_tests FAILED: "<<e.what()<<'\n';return 1;}
}
