#pragma once
#include "v50/turbine.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace v50 {
constexpr double pi = 3.1415926535897932384626433832795;
enum class NodeKind { Junction, Reservoir, Pump, Valve };
enum class Friction { Legacy, Fixed, QuasiSteady, Brunone, Zielke };
enum class Cavitation { None, DVCM };
struct Pump {
    int scenario=1, check_valve=0, specific_speed=1;
    double ramp_time=1, rated_rpm=1000, efficiency=.8, inertia=1;
    double rated_flow=1, rated_head=1, suction_head=0;
    // Suter curves sampled at 5 degree intervals, theta=atan2(alpha,v).
    std::vector<double> head_curve, torque_curve;
};
struct Valve {
    int type=2;
    double closing_time=1, start_time=0, outlet_head=0;
    double closure_exponent=0; // >0: (1-t/tc)^exponent; 0: legacy table
    std::vector<double> opening; // 21 points including both endpoints, normalized
};
// Prescribed withdrawal multiplier; this is not a valve opening law.
// t=start retains the pre-event value, including an instantaneous event at t=0.
struct DemandRamp {
    bool enabled=false;
    double start=0, duration=0, multiplier=1;
    double factor(double t) const {
        if(!enabled||t<=start) return 1;
        if(duration==0||t>=start+duration) return multiplier;
        return 1+(multiplier-1)*(t-start)/duration;
    }
};
struct Node {
    int id=0;
    NodeKind kind=NodeKind::Junction;
    double elevation=0, demand=0, reservoir_head=0;
    // Optional source snapshot head; required for junctions with only device
    // edges. NaN means infer it from the incident pipe endpoint states.
    double initial_head=std::numeric_limits<double>::quiet_NaN();
    // q=C sqrt(max(H-z,0)), C in m^(5/2)/s. The supplied demand is the
    // initial total withdrawal and must match this law, not be added to it.
    bool pressure_dependent_demand=false, fixed_head_tank=false;
    double demand_coefficient=0;
    std::vector<int> starts, ends; // external pipe IDs; Q positive starts -> ends
    Pump pump;
    Valve valve;
    DemandRamp demand_ramp;
    double demand_at(double t) const {return demand*demand_ramp.factor(t);}
    double demand_at(double t,double head) const {
        return pressure_dependent_demand ? demand_coefficient*std::sqrt(std::max(0.,head-elevation))*demand_ramp.factor(t) : demand_at(t);
    }
};
// Head rise in m, flow in m^3/s, at one prescribed constant speed. This is a
// forward-flow quadratic boundary, not a four-quadrant or pump-trip model.
struct ConstantSpeedPump {
    int id=0, upstream_node=0, downstream_node=0;
    double head_a0=0, head_a1=0, head_a2=0, initial_flow=0;
    // Ideal non-return boundary: q>=0, r=Hd-Hu-head_curve(q)>=0,
    // q*r=0. With q=0 the downstream head may exceed shutoff head.
    bool non_return=false;
    // Explicit numerical-reference compatibility only: continue the same
    // quadratic into forward-flow negative-head operation. Not a validated
    // four-quadrant machine map, and disabled for ordinary pump models.
    bool allow_negative_head_extrapolation=false;
};
// Separate endpoint IDs are retained. resistance is m/(m^3/s)^2 and the
// conductance multiplier is K(t)/K0, not mechanical valve opening angle.
// Empty conductance means fully open; otherwise interpolation is linear,
// strictly within the supplied times. A zero multiplier gives exact q=0.
// Optional analytic C2 ramp for controlled time-convergence experiments.
// It starts fully open and reaches final_conductance with zero first and
// second derivatives at both endpoints; it is not a mechanical closure model.
struct SmoothConductanceRamp {
    bool enabled=false;
    double start=0, duration=1, final_conductance=1;
    double at(double t) const {
        if(t<=start) return 1;
        if(t>=start+duration) return final_conductance;
        const double x=(t-start)/duration;
        const double smooth=x*x*x*(10+x*(-15+6*x));
        return 1+(final_conductance-1)*smooth;
    }
};
struct ResistanceValve {
    int id=0, upstream_node=0, downstream_node=0;
    double resistance=0, initial_flow=0;
    TurbineSeries conductance;
    SmoothConductanceRamp smooth_ramp;
    double conductance_at(double t) const {
        if(smooth_ramp.enabled) return smooth_ramp.at(t);
        return conductance.times.empty()&&conductance.values.empty()?1:conductance.at(t);
    }
};
struct Pipe {
    int id=0, start_node=0, end_node=0;
    double length=1, diameter=.1, wave_speed=1000, thickness=.001;
    double roughness=0, friction_flag=-1, hw_coefficient=120;
    double initial_head_start=0, initial_head_end=0, initial_flow=0;
    int reaches=0; // positive: fixed grid, independent of dt; zero: legacy/default policy
    double area() const { return pi*diameter*diameter/4; }
};
struct Leak { int pipe_id=0; double position=0, area=0, coefficient=1; };
struct Options {
    int reaches=16, interpolation=2;
    double duration=1, gravity=9.81, density=998.2, viscosity=1.004e-6;
    // Absolute-vapor minus atmospheric pressure, both divided by rho*g.
    double vapor_head=-10.1;
    double dt=0, cavity_weight=.5, brunone_coefficient=-1;
    // SI m^3/s allowance for supplied initial junction continuity only.
    // Import adapters may record a source solver's measured residual here;
    // transient Newton/characteristic acceptance is never relaxed by it.
    double initial_continuity_tolerance=1e-11;
    double young_modulus=210e9, bulk_modulus=2.19e9, poisson=.25;
    Friction friction=Friction::Legacy;
    Cavitation cavitation=Cavitation::DVCM;
    int output_every=1;
    bool precise_output=true;
    bool allow_subvapor=false; // PRC mathematical single-phase tests only
};
struct Network {
    Options options;
    std::vector<Pipe> pipes;
    std::vector<Node> nodes;
    std::vector<Leak> leaks;
    std::vector<Turbine> turbines; // separate two-port edges; existing NodeKind semantics are unchanged
    std::vector<ConstantSpeedPump> constant_speed_pumps;
    std::vector<ResistanceValve> resistance_valves;
    int probe_pipe=0, probe_grid=1;
    std::vector<std::string> warnings;
};
struct PipeState {
    int id=0;
    double dx=0, area=0, speed=0, B=0, fixed_f=0;
    // q_left is inflow into a grid point; q_right is outflow from it.
    std::vector<double> h, q_left, q_right, cavity, z, cavity_rate;
    std::vector<double> previous_velocity;
    std::vector<std::vector<double>> velocity_changes;
};
struct Diagnostics {
    double time=0, dt=0, max_cfl=0, max_junction_residual=0;
    double min_head=1e300, max_head=-1e300, max_cavity=0;
    std::size_t steps=0;
};
using Observer=std::function<void(double,const std::vector<PipeState>&,const Diagnostics&)>;
Network read_legacy(const std::filesystem::path& case_dir);
void read_options(Network&,const std::filesystem::path& file);
void validate_network(const Network&);
class LegacyWriter {
public:
    LegacyWriter(const std::filesystem::path&,const Network&);
    ~LegacyWriter();
    LegacyWriter(const LegacyWriter&)=delete;
    void write(double,const std::vector<PipeState>&,const Diagnostics&);
    void finish(const Diagnostics&);
private:
    struct Impl; Impl* p_;
};
class Solver {
public:
    explicit Solver(Network);
    void run(const Observer& observer={});
    void step(double dt);
    const std::vector<PipeState>& state() const {return states_;}
    const Diagnostics& diagnostics() const {return diag_;}
    const Network& network() const {return net_;}
private:
    Network net_;
    std::vector<PipeState> states_;
    std::vector<double> node_cavity_,node_rate_,pump_alpha_,pump_flow_;
    Diagnostics diag_;
    double base_dt_=0;
};
}
