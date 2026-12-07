#include "v50/prc.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace v50;
int checks=0;
void check(bool yes,const std::string& why) {++checks;if(!yes) throw std::runtime_error(why);}
void near(double got,double expected,double tolerance,const std::string& why) {
    check(std::isfinite(got)&&std::abs(got-expected)<=tolerance,why+": got "+std::to_string(got)+", expected "+std::to_string(expected));
}
template<class F> void rejected(F f,const std::string& why) {bool yes=false;try {f();} catch(const std::exception&) {yes=true;}check(yes,why);}
void connect(Network& n) {
    for(auto& node:n.nodes) {node.starts.clear();node.ends.clear();}
    for(const auto& p:n.pipes) for(auto& node:n.nodes) {
        if(node.id==p.start_node) node.starts.push_back(p.id);
        if(node.id==p.end_node) node.ends.push_back(p.id);
    }
}
Network fixture(bool unequal_area=false) {
    Network n;n.options.friction=Friction::Fixed;n.options.cavitation=Cavitation::None;
    n.options.dt=.01;n.options.duration=.6;n.options.reaches=8;
    Turbine t;t.id=907;t.upstream_node=22;t.downstream_node=35;
    t.runner_diameter=1;t.inlet_area=unequal_area?.01:1;t.outlet_area=unequal_area?.02:1;
    t.initial_flow=.2;t.initial_omega=10;t.inertia=2;t.viscous_drag=5;
    t.opening={{0,1},{1,1}};
    const double hydraulic_torque=n.options.density*.001*100,load=hydraulic_torque-50;
    t.electrical_torque={{0,.2,.21,1},{load,load,.5*load,.5*load}};
    t.map.speed_factors={1,30};t.map.openings={0,.5,1};
    // Constant positive-gate map: rotor response cannot change hydraulic state.
    t.map.discharge_factors={0,0,.02,.02,.02,.02};
    t.map.torque_factors={0,0,.001,.001,.001,.001};n.turbines={t};
    const double kinetic=std::pow(t.initial_flow/t.inlet_area,2)/(2*n.options.gravity)-std::pow(t.initial_flow/t.outlet_area,2)/(2*n.options.gravity);
    const double hu=120-kinetic,hd=20;
    Node a;a.id=10;a.kind=NodeKind::Reservoir;a.reservoir_head=hu;
    Node b;b.id=22;Node c;c.id=35;
    Node d;d.id=81;d.kind=NodeKind::Reservoir;d.reservoir_head=hd;n.nodes={a,b,c,d};
    Pipe up;up.id=101;up.start_node=10;up.end_node=22;up.length=100;up.diameter=1;up.wave_speed=1000;up.friction_flag=0;
    up.initial_head_start=up.initial_head_end=hu;up.initial_flow=.2;up.reaches=8;
    Pipe down=up;down.id=903;down.start_node=35;down.end_node=81;down.length=150;down.reaches=3;
    down.initial_head_start=down.initial_head_end=hd;n.pipes={up,down};connect(n);return n;
}
double prescribed_load(double time,double initial) {
    if(time<=.2) return initial;
    if(time>=.21) return .5*initial;
    return initial*(1-.5*(time-.2)/.01);
}
double exact_linear_rotor(double time,const Network& n) {
    const auto& t=n.turbines[0];const double initial_load=n.options.density*.001*100-t.viscous_drag*t.initial_omega;
    if(time<=.2) return t.initial_omega;
    const double tau=.01,c=t.viscous_drag,j=t.inertia,drop=.5*initial_load,s=time-.2;
    auto ramp=[&](double z) {return drop/(tau*c)*(z+j/c*std::expm1(-c*z/j));};
    return t.initial_omega+(s<=tau?ramp(s):drop/c+(ramp(tau)-drop/c)*std::exp(-c*(s-tau)/j));
}
double rotor_error(double dt) {
    auto n=fixture();n.options.dt=dt;PrcSolver s(n);s.run();
    return std::abs(s.turbine_state()[0].omega-exact_linear_rotor(n.options.duration,n));
}
void identical(const PrcSolver& a,const PrcSolver& b,const std::string& why) {
    near(a.diagnostics().time,b.diagnostics().time,0,why+" time");check(a.diagnostics().steps==b.diagnostics().steps,why+" steps");
    for(std::size_t k=0;k<a.state().size();++k) for(std::size_t j=0;j<a.state()[k].h.size();++j) {
        near(a.state()[k].h[j],b.state()[k].h[j],0,why+" head");
        near(a.state()[k].q_left[j],b.state()[k].q_left[j],0,why+" left flow");
        near(a.state()[k].q_right[j],b.state()[k].q_right[j],0,why+" right flow");
    }
    const auto& x=a.turbine_state()[0];const auto& y=b.turbine_state()[0];
    near(x.flow,y.flow,0,why+" device flow");near(x.omega,y.omega,0,why+" rotor speed");
    near(x.kinetic_energy,y.kinetic_energy,0,why+" rotor energy");near(x.step_shaft_work,y.step_shaft_work,0,why+" shaft work");
    near(a.prc_diagnostics().max_turbine_rotor_energy_residual,b.prc_diagnostics().max_turbine_rotor_energy_residual,0,why+" cumulative diagnostic");
}
}
int main() {
    try {
        // The hydraulic equilibrium is independent of omega in this constant-map
        // case, so the rotor has an independently solvable linear ODE.
        for(bool unequal:{false,true}) {
            auto n=fixture(unequal);PrcSolver s(n);const auto& t=n.turbines[0];
            check(s.turbine_state().size()==1,"one separate device edge");
            check(s.prc_diagnostics().global_unknowns==6,"four heads plus device flow and rotor speed");
            const double tau=n.options.density*.001*100,load=tau-t.viscous_drag*t.initial_omega;
            double expected=t.initial_omega;bool distinct_quadrature=false;
            for(int i=0;i<60;++i) {
                const auto old=s.turbine_state()[0];const double time=s.diagnostics().time,dt=.01;
                const double l0=prescribed_load(time,load),l1=prescribed_load(time+dt,load);
                expected=((t.inertia-.5*dt*t.viscous_drag)*expected+dt*tau-.5*dt*(l0+l1))/(t.inertia+.5*dt*t.viscous_drag);
                s.step(dt);const auto& v=s.turbine_state()[0];const double mid=.5*(old.omega+v.omega);
                near(v.omega,expected,2e-9,"independent scalar trapezoidal rotor solution");
                near(v.total_head,100,2e-8,"constant-map total head equilibrium");near(v.flow,.2,2e-11,"constant-map discharge equilibrium");
                near(s.state()[0].q_left.back(),v.flow,2e-11,"upstream port continuity");
                near(s.state()[1].q_right.front(),v.flow,2e-11,"downstream port continuity");
                near(v.step_shaft_work,dt*mid*tau,1e-8,"shaft work from torque and midpoint speed");
                near(v.step_electrical_work,dt*mid*.5*(l0+l1),1e-8,"electrical work from prescribed torque");
                near(v.step_drag_work,dt*t.viscous_drag*mid*mid,1e-8,"viscous drag work");
                const double delta_energy=.5*t.inertia*(v.omega*v.omega-old.omega*old.omega);
                near(delta_energy,v.step_shaft_work-v.step_electrical_work-v.step_drag_work,1e-8,"independently recomputed rotor work/energy");
                near(v.rotor_energy_residual,0,1e-8,"reported rotor energy residual");
                const double power_trapezoid=.5*dt*(l0*old.omega+l1*v.omega);
                const double quadrature_difference=.25*dt*(l1-l0)*(v.omega-old.omega);
                near(power_trapezoid-v.step_electrical_work,quadrature_difference,1e-8,"endpoint-power quadrature differs by cross term");
                distinct_quadrature=distinct_quadrature||std::abs(quadrature_difference)>1e-5;
            }
            check(distinct_quadrature,"load ramp distinguishes the two work quadratures");
            check(s.turbine_state()[0].omega>t.initial_omega,"load reduction accelerates rotor");
            if(unequal) check(std::abs(s.turbine_state()[0].upstream_head-s.turbine_state()[0].downstream_head-100)>10,"flange kinetic head is not silently omitted");
        }
        {
            const double e1=rotor_error(.01),e2=rotor_error(.005),e3=rotor_error(.0025);
            check(e1/e2>3.8&&e1/e2<4.2&&e2/e3>3.8&&e2/e3<4.2,"rotor second-order temporal convergence against analytic ODE");
            std::cout<<"rotor analytic omega errors dt .01/.005/.0025: "<<e1<<" "<<e2<<" "<<e3<<"\n";
        }
        // Nonconstant speed/gate discharge map creates a genuine hydraulic
        // transient. Compare map values and storage using independent formulas.
        {
            auto n=fixture();auto& t=n.turbines[0];const double initial_n11=t.initial_omega*60/(2*pi)/10;
            t.initial_flow=.2*(1-.01*initial_n11);for(auto& p:n.pipes) p.initial_flow=t.initial_flow;
            t.map.discharge_factors.clear();t.map.torque_factors.clear();
            for(double y:t.map.openings) for(double u:t.map.speed_factors) {
                t.map.discharge_factors.push_back(.02*y*(1-.01*u));t.map.torque_factors.push_back(.001*y);
            }
            t.opening={{0,.1,.2,.6},{1,1,.8,.8}};const double initial_load=n.options.density*.001*100-50;
            t.electrical_torque={{0,.6},{initial_load,initial_load}};PrcSolver s(n);double head_change=0;
            for(int i=0;i<40;++i) {
                const auto old=s.state();s.step(.01);const auto& v=s.turbine_state()[0];
                const double unit_speed=v.omega*60/(2*pi)/std::sqrt(v.total_head);
                near(v.flow,.02*v.gate*(1-.01*unit_speed)*std::sqrt(v.total_head),3e-10,"coupled nonlinear map flow independent formula");
                near(v.hydraulic_torque,n.options.density*.001*v.gate*v.total_head,1e-7,"coupled hydraulic torque independent formula");
                near(s.state()[0].q_left.back(),v.flow,3e-10,"coupled upstream device flux");near(s.state()[1].q_right.front(),v.flow,3e-10,"coupled downstream device flux");
                double storage_change=0;
                for(std::size_t k=0;k<old.size();++k) for(std::size_t j=0;j<old[k].h.size();++j)
                    storage_change+=(j==0||j+1==old[k].h.size()?.5:1)*old[k].dx*n.options.gravity*old[k].area/(old[k].speed*old[k].speed)*(s.state()[k].h[j]-old[k].h[j]);
                const double influx=.005*(old[0].q_right.front()+s.state()[0].q_right.front()-old[1].q_left.back()-s.state()[1].q_left.back());
                near(storage_change,influx,2e-10,"two-port device cancels from physical water storage audit");
                check(v.shaft_power<=v.hydraulic_power+1e-6,"coupled turbine passivity");
                head_change=std::max(head_change,std::abs(v.total_head-100));
            }
            check(head_change>.1,"gate motion produces a hydraulic head response");
            check(std::abs(s.turbine_state()[0].omega-t.initial_omega)>.01,"hydraulic torque couples back to rotor");
            auto reverse=n;for(auto& p:reverse.pipes) {std::swap(p.start_node,p.end_node);std::swap(p.initial_head_start,p.initial_head_end);p.initial_flow=-p.initial_flow;}connect(reverse);
            PrcSolver a(n),b(reverse);a.run();b.run();
            near(a.turbine_state()[0].omega,b.turbine_state()[0].omega,2e-8,"pipe-orientation-independent rotor");
            near(a.turbine_state()[0].flow,b.turbine_state()[0].flow,2e-10,"pipe-orientation-independent turbine flow");
        }
        // The closed-gate, zero-hydraulic-torque idealization gives an exact
        // independent inertial deceleration under a prescribed electrical torque.
        {
            auto n=fixture();auto& t=n.turbines[0];t.opening={{0,.6},{0,0}};t.initial_flow=0;t.viscous_drag=0;
            t.electrical_torque={{0,.2,.21,.6},{0,0,2,2}};for(auto& p:n.pipes) p.initial_flow=0;
            PrcSolver s(n);s.run();const auto& v=s.turbine_state()[0];
            const double electrical_impulse=.5*.01*2+(.6-.21)*2;
            near(v.omega,t.initial_omega-electrical_impulse/t.inertia,1e-10,"closed-gate rotor analytical impulse");
            near(v.flow,0,1e-13,"closed-gate zero discharge");near(v.hydraulic_torque,0,0,"closed-gate zero hydraulic torque");
            near(v.step_shaft_work,0,0,"closed-gate zero shaft work");
        }
        // Near shut-off, current step work becomes much smaller than the
        // initial rated torque scale. Newton must satisfy the actual-work
        // residual, not stop only on a residual divided by initial torque.
        for(double dt:{.005,.0025}) {
            auto n=fixture();n.options.dt=dt;n.options.duration=3.2;
            auto& t=n.turbines[0];t.inertia=100000;t.viscous_drag=0;
            t.initial_flow=.8;n.nodes[0].reservoir_head=400;n.nodes[3].reservoir_head=300;
            n.pipes[0].length=1000;n.pipes[0].reaches=20;n.pipes[1].length=200;n.pipes[1].reaches=7;
            for(auto& p:n.pipes) {p.initial_flow=t.initial_flow;p.friction_flag=.015;}
            const double velocity=t.initial_flow/n.pipes[0].area();
            const double loss_per_m=.015*velocity*velocity/(2*n.options.gravity);
            n.pipes[0].initial_head_start=400;n.pipes[0].initial_head_end=400-1000*loss_per_m;
            n.pipes[1].initial_head_start=300+200*loss_per_m;n.pipes[1].initial_head_end=300;
            const double initial_head=n.pipes[0].initial_head_end-n.pipes[1].initial_head_start;
            const double initial_speed=t.initial_omega*60/(2*pi)/std::sqrt(initial_head);
            const double initial_torque=.8*n.options.density*n.options.gravity*t.initial_flow*initial_head/t.initial_omega;
            t.map.speed_factors={.2*initial_speed,initial_speed,1.8*initial_speed};
            t.map.discharge_factors.clear();t.map.torque_factors.clear();
            for(double gate:t.map.openings) for(double speed:t.map.speed_factors) {
                t.map.discharge_factors.push_back(t.initial_flow/std::sqrt(initial_head)*gate);
                t.map.torque_factors.push_back(initial_torque/(n.options.density*initial_head)*gate*(2-speed/initial_speed));
            }
            t.electrical_torque={{0,.2,.22,3.2},{initial_torque,initial_torque,0,0}};
            t.opening={{0,.3,3,3.2},{1,1,0,0}};
            PrcSolver s(n);double smallest_positive_work=1e300;
            s.run([&](double,const auto&,const auto& diagnostics) {
                if(!diagnostics.steps)return;
                const auto& v=s.turbine_state()[0];
                const double scale=std::max({1.,std::abs(v.step_kinetic_energy_change),std::abs(v.step_shaft_work),
                                            std::abs(v.step_electrical_work),std::abs(v.step_drag_work)});
                const double residual=v.step_kinetic_energy_change-v.step_shaft_work+v.step_electrical_work+v.step_drag_work;
                check(std::abs(residual)<=1e-8+1e-9*scale,"closing-tail actual rotor work tolerance");
                if(v.gate>0&&v.step_shaft_work>0)smallest_positive_work=std::min(smallest_positive_work,v.step_shaft_work);
            });
            near(s.diagnostics().time,3.2,0,"small-step closure reaches final time");
            near(s.turbine_state()[0].flow,0,1e-12,"small-step gate reaches zero flow");
            check(smallest_positive_work<.01*initial_torque*dt*t.initial_omega,
                  "regression reaches work far below initial torque scale");
        }
        {
            auto n=fixture();n.options.dt=.017;n.options.duration=.6;PrcSolver s(n);std::vector<double> times;
            s.run([&](double time,const std::vector<PipeState>&,const Diagnostics&){times.push_back(time);});
            near(times.back(),.6,0,"exact final turbine output time");check(times.size()==s.diagnostics().steps+1,"observer every accepted turbine step");
        }
        // Initial supplied steady values are checked, never silently repaired.
        {
            auto n=fixture();n.turbines[0].electrical_torque.values[0]+=1;rejected([&]{PrcSolver s(n);},"initial torque imbalance rejected");
            n=fixture();n.turbines[0].initial_flow=.3;rejected([&]{PrcSolver s(n);},"initial map-flow mismatch rejected");
            n=fixture();n.pipes[0].initial_flow=.1;rejected([&]{PrcSolver s(n);},"initial port continuity mismatch rejected");
            n=fixture();rejected([&]{Solver s(n);},"explicit solver cannot silently omit turbine edge");
            n=fixture();n.nodes[1].kind=NodeKind::Reservoir;n.nodes[1].reservoir_head=120;rejected([&]{PrcSolver s(n);},"unsupported reservoir device port rejected");
        }
        // After an inadmissible forward step, both public and hidden nonlinear
        // states must remain usable for a subsequent valid step.
        {
            auto n=fixture();const double initial_n11=10*60/(2*pi)/10;n.turbines[0].map.speed_factors.back()=initial_n11*1.00001;
            PrcSolver s(n),fresh(n);rejected([&]{s.step(.3);},"future speed outside map rejected");
            identical(s,fresh,"map-domain failure rollback");s.step(.1);fresh.step(.1);identical(s,fresh,"valid step after map-domain failure");
            rejected([&]{s.step(1);},"time-series extrapolation rejected");identical(s,fresh,"time-domain failure rollback");
        }
        std::cout<<"PRC turbine coupling: "<<checks<<" checks passed\n";return 0;
    } catch(const std::exception& e) {std::cerr<<"PRC turbine coupling failed after "<<checks<<" checks: "<<e.what()<<"\n";return 1;}
}
