#include "v50/prc.hpp"
#include "v50/physics.hpp"
#include <Eigen/SparseLU>
#include <algorithm>
#include <array>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace v50 {
namespace {
void require(bool ok,const std::string& why) {if(!ok) throw std::runtime_error("PRC: "+why);}
// Avoid constructing a std::string on every successful numerical check.
void require(bool ok,const char* why) {if(!ok) throw std::runtime_error(std::string("Water: ")+why);}
Friction model(const Options& o,const Pipe& p) {
    if(o.friction!=Friction::Legacy) return o.friction;
    if(p.friction_flag>=0||p.friction_flag==-1) return Friction::Fixed;
    if(p.friction_flag==-2) return Friction::QuasiSteady;
    if(p.friction_flag==-3) return Friction::Brunone;
    throw std::runtime_error("PRC: unsupported legacy friction flag");
}
double interp(double x,double y,double s) {return x+(y-x)*s;}
using Sparse=Eigen::SparseMatrix<double>;
using Triplet=Eigen::Triplet<double>;
constexpr double lambda=.5;
struct RotorBalance {
    double shaft_work=0,electrical_work=0,drag_work=0,energy_change=0;
    double torque_residual=0,energy_residual=0,energy_tolerance=0;
};
RotorBalance rotor_balance(const Turbine& turbine,const TurbineState& old,double omega,
                           double hydraulic_torque,double electrical_torque,double dt) {
    const double speed=.5*(omega+old.omega);
    const double shaft=.5*(hydraulic_torque+old.hydraulic_torque);
    const double load=.5*(electrical_torque+old.electrical_torque);
    const double drag=.5*(turbine.viscous_drag*omega+old.drag_torque);
    RotorBalance b;b.shaft_work=dt*speed*shaft;b.electrical_work=dt*speed*load;b.drag_work=dt*speed*drag;
    b.energy_change=.5*turbine.inertia*(omega-old.omega)*(omega+old.omega);
    b.torque_residual=turbine.inertia*(omega-old.omega)/dt-shaft+load+drag;
    b.energy_residual=b.energy_change-b.shaft_work+b.electrical_work+b.drag_work;
    const double scale=std::max({1.,std::abs(b.energy_change),std::abs(b.shaft_work),
                                  std::abs(b.electrical_work),std::abs(b.drag_work)});
    b.energy_tolerance=1e-8+1e-9*scale;
    return b;
}
}
struct PrcSolver::Impl {
    struct Head {std::size_t node=0;bool reservoir=false;double prescribed=0;};
    struct Valve {std::size_t node=0;int up=-1,down=-1,flow=-1;double resistance=0,flow_scale=1;};
    struct Turbine {std::size_t index=0;int up=-1,down=-1,flow=-1,omega=-1;double flow_scale=1,torque_scale=1;};
    struct Device {std::size_t index=0;int up=-1,down=-1,flow=-1;double flow_scale=1,head_scale=1;};
    std::vector<Head> heads;
    std::vector<Valve> valves;
    std::vector<Turbine> turbines;
    std::vector<Device> pumps,resistance_valves;
    std::vector<std::array<int,2>> endpoints;
    std::vector<Friction> friction;
    std::vector<double> value;
    // Fixed sparsity of the TNET3 device network, shared by both methods.
    Eigen::SparseLU<Sparse> lu;
    bool analyzed=false;
    struct Response {double k=0,l=0;std::vector<double> left,right,pivot;};
    std::vector<Response> cache;
};
PrcSolver::PrcSolver(Network network,bool compensated):net_(std::move(network)),p_(std::make_unique<Impl>()),comp_(compensated) {
    p_->cache.resize(net_.pipes.size());
    validate_network(net_);
    const auto& o=net_.options;
    require(o.cavitation==Cavitation::None,"this PRC milestone is single-phase; DVCM is available only in the separate explicit solver");
    require(net_.leaks.empty(),"PRC interior-leak splitting is not yet verified; use the explicit solver");
    if(net_.probe_pipe==0) net_.probe_pipe=net_.pipes.front().id;
    std::unordered_map<int,std::size_t> nodes,pipes;
    for(std::size_t i=0;i<net_.nodes.size();++i) {
        nodes[net_.nodes[i].id]=i;
        require(net_.nodes[i].kind!=NodeKind::Pump,"PRC pump boundaries are not implemented; use the explicit solver");
    }
    base_dt_=std::numeric_limits<double>::infinity();
    for(std::size_t i=0;i<net_.pipes.size();++i) {
        auto& p=net_.pipes[i];pipes[p.id]=i;
        if(p.wave_speed==-1) p.wave_speed=std::sqrt(o.bulk_modulus/o.density/(1+o.bulk_modulus*p.diameter*(1-o.poisson*o.poisson)/(o.young_modulus*p.thickness)));
        const auto fm=model(o,p);
        require(fm==Friction::Fixed||fm==Friction::QuasiSteady,"PRC Brunone/Zielke coupling is not verified; use the explicit solver");
        p_->friction.push_back(fm);
        require(p.reaches>=0,"pipe reaches must be nonnegative");
        const int count=p.reaches>0?p.reaches:o.reaches;
        PipeState s;s.id=p.id;s.area=p.area();s.speed=p.wave_speed;s.dx=p.length/count;s.B=s.speed/(o.gravity*s.area);
        base_dt_=std::min(base_dt_,s.dx/s.speed);
        s.h.resize(count+1);s.z.resize(count+1);s.q_left.assign(count+1,p.initial_flow);s.q_right=s.q_left;
        s.cavity.assign(count+1,0);s.cavity_rate.assign(count+1,0);s.previous_velocity.assign(count+1,p.initial_flow/s.area);s.velocity_changes.resize(count+1);
        if(fm==Friction::Fixed) {
            if(p.friction_flag>=0) s.fixed_f=p.friction_flag;
            else {
                require(p.initial_flow!=0,"cannot infer fixed friction from zero initial flow; provide a nonnegative factor explicitly");
                const double u=p.initial_flow/s.area;
                s.fixed_f=(p.initial_head_start-p.initial_head_end)*2*o.gravity*p.diameter/(p.length*u*std::abs(u));
                require(s.fixed_f>=-1e-12,"initial headloss opposes initial flow");s.fixed_f=std::max(0.,s.fixed_f);
            }
        }
        for(int j=0;j<=count;++j) {
            const double fraction=static_cast<double>(j)/count;
            s.h[j]=interp(p.initial_head_start,p.initial_head_end,fraction);
            s.z[j]=interp(net_.nodes[nodes.at(p.start_node)].elevation,net_.nodes[nodes.at(p.end_node)].elevation,fraction);
            require(o.allow_subvapor||s.h[j]>=o.vapor_head+s.z[j],"initial state is below vapor pressure");
        }
        states_.push_back(std::move(s));p_->endpoints.push_back({-1,-1});
    }
    if(o.dt>0) base_dt_=o.dt;
    auto add=[&](std::size_t node,bool reservoir,double prescribed,double initial) {
        int id=static_cast<int>(p_->heads.size());p_->heads.push_back({node,reservoir,prescribed});p_->value.push_back(initial);return id;
    };
    for(std::size_t i=0;i<net_.nodes.size();++i) {
        const auto& node=net_.nodes[i];
        if(node.kind==NodeKind::Valve) {
            require(node.ends.size()==1&&node.starts.size()<=1&&node.demand==0,"valve requires one inlet, at most one outlet, and no colocated demand");
            const auto ku=pipes.at(node.ends.front());
            Impl::Valve v;v.node=i;
            v.up=add(i,false,0,states_[ku].h.back());p_->endpoints[ku][1]=v.up;
            if(!node.starts.empty()) {
                const auto kd=pipes.at(node.starts.front());v.down=add(i,false,0,states_[kd].h.front());p_->endpoints[kd][0]=v.down;
            }
            const double q=net_.pipes[ku].initial_flow;
            const double hd=v.down>=0?p_->value[v.down]:node.valve.outlet_head;
            if(q!=0) v.resistance=(p_->value[v.up]-hd)/(q*std::abs(q));
            else require(valve_opening(node.valve,0)==0,"open valve at zero initial flow has no identifiable resistance");
            require(v.resistance>=0&&std::isfinite(v.resistance),"invalid initial valve resistance");
            v.flow_scale=std::max(1e-6,std::abs(q));p_->valves.push_back(v);
        } else {
            double initial=node.kind==NodeKind::Reservoir?node.reservoir_head:node.initial_head;
            bool first=!std::isfinite(initial);
            for(bool start:{true,false}) for(int id:start?node.starts:node.ends) {
                const auto& s=states_[pipes.at(id)];const double h=start?s.h.front():s.h.back();
                if(first) {initial=h;first=false;} else require(std::abs(initial-h)<1e-6,"inconsistent junction initial heads");
            }
            require(std::isfinite(initial),"node has no identifiable initial head");
            if(std::isfinite(node.initial_head))
                require(std::abs(initial-node.initial_head)<1e-6,"source node head and pipe initial head disagree");
            const bool reservoir=node.kind==NodeKind::Reservoir;
            require(!reservoir||std::abs(initial-node.reservoir_head)<1e-6,"reservoir and initial head disagree");
            const int id=add(i,reservoir,node.reservoir_head,initial);
            if(node.pressure_dependent_demand) {
                const double predicted=node.demand_at(0,initial);
                require(std::abs(predicted-node.demand)<=1e-11+1e-7*std::max(std::abs(node.demand),1e-6),
                        "pressure-dependent demand does not reproduce the supplied initial withdrawal");
            }
            for(int pipe:node.starts) p_->endpoints[pipes.at(pipe)][0]=id;
            for(int pipe:node.ends) p_->endpoints[pipes.at(pipe)][1]=id;
        }
    }
    for(auto& v:p_->valves) {
        v.flow=static_cast<int>(p_->value.size());
        p_->value.push_back(net_.pipes[pipes.at(net_.nodes[v.node].ends.front())].initial_flow);
    }
    std::unordered_map<int,int> node_heads;
    for(std::size_t i=0;i<p_->heads.size();++i)
        if(net_.nodes[p_->heads[i].node].kind==NodeKind::Junction||p_->heads[i].reservoir)
            node_heads[net_.nodes[p_->heads[i].node].id]=static_cast<int>(i);
    std::vector<double> initial_balance(p_->heads.size());
    std::vector<double> initial_balance_scale(p_->heads.size(),1e-6);
    std::vector<bool> turbine_port(p_->heads.size(),false);
    for(std::size_t i=0;i<p_->heads.size();++i)
        initial_balance[i]=net_.nodes[p_->heads[i].node].demand_at(0,p_->value[i]);
    for(std::size_t k=0;k<states_.size();++k) {
        initial_balance[p_->endpoints[k][0]]+=states_[k].q_right.front();
        initial_balance[p_->endpoints[k][1]]-=states_[k].q_left.back();
        initial_balance_scale[p_->endpoints[k][0]]+=std::abs(states_[k].q_right.front());
        initial_balance_scale[p_->endpoints[k][1]]+=std::abs(states_[k].q_left.back());
    }
    auto add_device=[&](std::size_t index,int id,int up,int down,double flow) {
        Impl::Device edge;edge.index=index;edge.up=node_heads.at(up);edge.down=node_heads.at(down);
        edge.flow=static_cast<int>(p_->value.size());p_->value.push_back(flow);
        edge.flow_scale=std::max(1e-6,std::abs(flow));
        edge.head_scale=std::max(1.,std::abs(p_->value[edge.down]-p_->value[edge.up]));
        initial_balance[edge.up]+=flow;initial_balance[edge.down]-=flow;
        initial_balance_scale[edge.up]+=std::abs(flow);initial_balance_scale[edge.down]+=std::abs(flow);
        turbine_port[edge.up]=turbine_port[edge.down]=true;
        PrcDeviceState state;state.id=id;state.upstream_head=p_->value[edge.up];
        state.downstream_head=p_->value[edge.down];state.flow=flow;
        return std::make_pair(edge,state);
    };
    for(std::size_t i=0;i<net_.constant_speed_pumps.size();++i) {
        const auto& v=net_.constant_speed_pumps[i];
        auto pair=add_device(i,v.id,v.upstream_node,v.downstream_node,v.initial_flow);
        auto& s=pair.second;
        const double gain=v.head_a0+v.initial_flow*(v.head_a1+v.head_a2*v.initial_flow);
        const double slack=s.downstream_head-s.upstream_head-gain;
        s.non_return_closed=v.non_return&&v.initial_flow==0;
        require(s.non_return_closed?slack>=-(1e-8+1e-7*pair.first.head_scale):std::abs(slack)<=1e-8+1e-7*pair.first.head_scale,
                "constant-speed pump initial head gain disagrees with supplied steady state");
        p_->pumps.push_back(pair.first);pump_states_.push_back(s);
    }
    for(std::size_t i=0;i<net_.resistance_valves.size();++i) {
        const auto& v=net_.resistance_valves[i];
        auto pair=add_device(i,v.id,v.upstream_node,v.downstream_node,v.initial_flow);
        auto& s=pair.second;s.conductance=v.conductance_at(0);
        if(s.conductance==0)
            require(v.initial_flow==0,"closed resistance valve has nonzero supplied initial flow");
        else {
            const double loss=v.resistance*v.initial_flow*std::abs(v.initial_flow)/(s.conductance*s.conductance);
            require(std::isfinite(loss)&&std::abs(s.upstream_head-s.downstream_head-loss)<=1e-8+1e-7*pair.first.head_scale,
                    "resistance valve initial loss disagrees with supplied steady state");
        }
        p_->resistance_valves.push_back(pair.first);valve_states_.push_back(s);
    }
    for(std::size_t i=0;i<net_.turbines.size();++i) {
        const auto& t=net_.turbines[i];
        Impl::Turbine edge;edge.index=i;
        edge.up=node_heads.at(t.upstream_node);edge.down=node_heads.at(t.downstream_node);
        edge.flow=static_cast<int>(p_->value.size());p_->value.push_back(t.initial_flow);
        edge.omega=static_cast<int>(p_->value.size());p_->value.push_back(t.initial_omega);
        const double hu=p_->value[edge.up],hd=p_->value[edge.down];
        const double gate=t.opening.at(0),electrical=t.electrical_torque.at(0),drag=t.viscous_drag*t.initial_omega;
        const double head=turbine_total_head(t,hu,hd,t.initial_flow,o.gravity);
        const auto evaluated=evaluate_turbine(t,head,t.initial_omega,gate,o.density,o.gravity);
        edge.flow_scale=std::max(1e-6,std::abs(t.initial_flow));
        edge.torque_scale=std::max({1.,std::abs(evaluated.torque),std::abs(electrical),std::abs(drag)});
        require(std::abs(t.initial_flow-evaluated.flow)<=1e-11+1e-7*edge.flow_scale,
                "turbine "+std::to_string(t.id)+" initial flow disagrees with map; supplied steady state was not adjusted");
        require(std::abs(evaluated.torque-electrical-drag)<=1e-7*edge.torque_scale,
                "turbine "+std::to_string(t.id)+" initial rotor torques are not in steady equilibrium");
        initial_balance[edge.up]+=t.initial_flow;initial_balance[edge.down]-=t.initial_flow;
        initial_balance_scale[edge.up]+=std::abs(t.initial_flow);initial_balance_scale[edge.down]+=std::abs(t.initial_flow);
        turbine_port[edge.up]=turbine_port[edge.down]=true;
        TurbineState state;state.id=t.id;state.upstream_head=hu;state.downstream_head=hd;state.total_head=head;
        state.flow=t.initial_flow;state.omega=t.initial_omega;state.gate=gate;
        state.hydraulic_torque=evaluated.torque;state.electrical_torque=electrical;state.drag_torque=drag;
        state.hydraulic_power=o.density*o.gravity*head*state.flow;state.shaft_power=evaluated.torque*state.omega;
        state.electrical_power=electrical*state.omega;state.drag_power=drag*state.omega;
        state.kinetic_energy=.5*t.inertia*state.omega*state.omega;
        require(std::isfinite(state.kinetic_energy)&&std::isfinite(state.hydraulic_power),"non-finite initial turbine energy/power");
        turbine_states_.push_back(state);p_->turbines.push_back(edge);
    }
    for(std::size_t i=0;i<turbine_port.size();++i)
        if(!p_->heads[i].reservoir&&(turbine_port[i]||net_.nodes[p_->heads[i].node].pressure_dependent_demand))
        require(std::abs(initial_balance[i])<=o.initial_continuity_tolerance+1e-7*initial_balance_scale[i],
                "device port or pressure-dependent node initial continuity is inconsistent; supplied flows were not adjusted");
    prc_diag_.global_unknowns=p_->value.size();
    net_.warnings.push_back("PRC uses a fixed spatial mesh, constant physical wave speed, Schur condensation, and crossed trapezoidal Darcy sources. Its frictional physical-storage correction is documented in docs/prc.md.");
    if(o.allow_subvapor) net_.warnings.push_back("PRC vapor-head guard is disabled for mathematical single-phase tests; sub-vapor states are not physical liquid predictions.");
    for(const auto& node:net_.nodes) if(node.fixed_head_tank)
        net_.warnings.push_back("Node "+std::to_string(node.id)+": tank head is frozen at its initial value for the short transient; tank volume and water-level evolution are not solved.");
    if(!p_->pumps.empty()) net_.warnings.push_back("Constant-speed pump edges use a prescribed forward-flow quadratic head curve. Pump trips, rotor inertia and reverse flow are not modeled. A non_return=true edge explicitly uses ideal instantaneous non-return complementarity; finite check-valve motion is not modeled.");
    for(const auto& p:net_.constant_speed_pumps) if(p.allow_negative_head_extrapolation)
        net_.warnings.push_back("Pump "+std::to_string(p.id)+": forward-flow negative-head quadratic extrapolation is explicitly enabled for numerical-reference compatibility; this is not a validated physical pump characteristic.");
    diag_.min_head=std::numeric_limits<double>::infinity();diag_.max_head=-diag_.min_head;
    for(const auto& s:states_) for(double h:s.h) {diag_.min_head=std::min(diag_.min_head,h);diag_.max_head=std::max(diag_.max_head,h);}
    for(std::size_t i=0;i<p_->heads.size();++i) {
        require(o.allow_subvapor||p_->value[i]>=o.vapor_head+net_.nodes[p_->heads[i].node].elevation,
                "initial device-only node is below vapor pressure");
        diag_.min_head=std::min(diag_.min_head,p_->value[i]);diag_.max_head=std::max(diag_.max_head,p_->value[i]);
    }
}
PrcSolver::~PrcSolver()=default;

void PrcSolver::step(double dt) {
    require(std::isfinite(dt)&&dt>0,"time step must be finite and positive");
    require(std::isfinite(diag_.time+dt)&&diag_.time+dt>diag_.time,"time step does not advance finite time");
    const auto& o=net_.options;
    const std::size_t nh=p_->heads.size(),nu=p_->value.size();
    auto source=[&](std::size_t k,double q) {
        const auto& p=net_.pipes[k];const auto& s=states_[k];
        if(p_->friction[k]==Friction::Fixed) return s.fixed_f*q*std::abs(q)/(2*p.diameter*s.area);
        const double re=std::abs(q)*p.diameter/(s.area*o.viscosity);
        if(re<=2300) return 32*o.viscosity*q/(p.diameter*p.diameter);
        return darcy_factor(re,p.roughness/p.diameter)*q*std::abs(q)/(2*p.diameter*s.area);
    };
    struct Flow {double q,derivative;};
    auto inverse=[&](std::size_t k,double rhs)->Flow {
        require(std::isfinite(rhs),"non-finite characteristic source");
        const auto& p=net_.pipes[k];const auto& s=states_[k];
        if(p_->friction[k]==Friction::Fixed) {
            const double resistance=lambda*dt*s.fixed_f/(2*p.diameter*s.area);
            // Same cancellation-safe root as the explicit network MOC solver.
            const double discr=1+4*resistance*std::abs(rhs);
            if(std::isfinite(discr)&&std::abs(rhs)<1e300) {
                const double root=std::sqrt(discr);
                return {2*rhs/(1+root),1/root};
            }
            const double q=resistance_flow(rhs,1,resistance);
            return {q,1/(1+2*resistance*std::abs(q))};
        }
        double lo=0,hi=std::abs(rhs);
        for(int j=0;j<64;++j) {const double mid=.5*(lo+hi);if(mid+lambda*dt*source(k,mid)>std::abs(rhs)) hi=mid;else lo=mid;}
        const double q=std::copysign(.5*(lo+hi),rhs);
        const double delta=1e-5*std::max(std::abs(q),s.area*o.viscosity/p.diameter);
        const double derivative=(source(k,q+delta)-source(k,q-delta))/(2*delta);
        require(std::isfinite(derivative)&&derivative>=0,"non-monotone Darcy source");
        return {q,1/(1+lambda*dt*derivative)};
    };
    struct Condensed {
        double k=0,l=0;
        std::vector<double> plus,minus,particular;
        std::array<double,4> matrix{};
        std::array<double,2> rhs{};
        // Compensated iMOC (Koo 2022 Eq. 12). At a junction use H,
        // at each reach endpoint use Q. Eliminate interior heads by adding
        // characteristics at a common location. The flow Jacobian is SPD.
        double b=0,g=0;
        std::vector<double> q,trial;
        struct Col {double z,d0,d1,u;};
        std::vector<Col> factor;
    };
    std::vector<Condensed> blocks(states_.size());
    std::vector<double> scale(nh,0);
    double max_cfl=0;
    for(std::size_t k=0;k<states_.size();++k) {
        const auto& s=states_[k];auto& c=blocks[k];const auto last=s.h.size()-1;
        const double alpha=s.speed*dt/s.dx;max_cfl=std::max(max_cfl,alpha);
        if(comp_) {
            require(p_->friction[k]==Friction::Fixed,"water comparison requires fixed Darcy factor");
            const double d=1/(alpha*alpha);
            c.k=.5*(1+d); c.l=.5*(1-d); c.b=1/(alpha*s.B);
            c.g=.5*dt*d*s.fixed_f/(2*net_.pipes[k].diameter*s.area);
            c.q=s.q_right; c.trial.resize(last+1); c.factor.resize(last+1);
            c.plus.resize(last+1); c.minus.resize(last+1);
            for(std::size_t j=0;j<=last;++j) {
                const double q=c.q[j],v=(c.k-c.g*std::abs(q))*q;
                if(j<last) c.plus[j+1]=v-c.l*c.q[j+1]+c.b*s.h[j];
                if(j>0)    c.minus[j-1]=v-c.l*c.q[j-1]-c.b*s.h[j];
            }
            // Same head-equivalent row normalization as PRC.
            scale[p_->endpoints[k][0]]+=c.k*alpha/s.B;
            scale[p_->endpoints[k][1]]+=c.k*alpha/s.B;
            continue;
        }
        c.k=(alpha+1/alpha)/(2*s.B);c.l=(alpha-1/alpha)/(2*s.B);
        require(std::isfinite(c.k)&&c.k>std::abs(c.l),"CFL is outside the numerically resolved coefficient range");
        c.plus.resize(last+1);c.minus.resize(last+1);
        for(std::size_t j=1;j<=last;++j)
            c.plus[j]=c.k*s.h[j-1]-c.l*s.h[j]+s.q_right[j-1]-(1-lambda)*dt*source(k,s.q_right[j-1]);
        for(std::size_t j=0;j<last;++j)
            c.minus[j]=-c.k*s.h[j+1]+c.l*s.h[j]+s.q_left[j+1]-(1-lambda)*dt*source(k,s.q_left[j+1]);
        c.matrix={c.k,-c.l,-c.l,c.k};c.rhs={c.minus[0],-c.plus[last]};
        if(last>1) {
            const auto m=last-1;
            c.particular.resize(m);
            for(std::size_t j=0;j<m;++j) c.particular[j]=c.plus[j+1]-c.minus[j+1];
            auto& cache=p_->cache[k];
            if(cache.k!=c.k||cache.l!=c.l) {
                cache.k=c.k; cache.l=c.l;
                cache.left.resize(m);cache.pivot.resize(m);
                for(std::size_t j=0;j<m;++j) {
                    const double d=2*c.k-(j>0?c.l*c.l*cache.pivot[j-1]:0.);
                    require(std::isfinite(d)&&d>0,"invalid pressure pivot");
                    cache.pivot[j]=1/d;
                    cache.left[j]=c.l*(j?cache.left[j-1]:1.)*cache.pivot[j];
                }
                for(std::size_t j=m-1;j>0;--j)
                    cache.left[j-1]+=c.l*cache.pivot[j-1]*cache.left[j];
                cache.right.assign(cache.left.rbegin(),cache.left.rend());
            }
            c.particular[0]*=cache.pivot[0];
            for(std::size_t j=1;j<m;++j) c.particular[j]=(c.particular[j]+c.l*c.particular[j-1])*cache.pivot[j];
            for(std::size_t j=m-1;j>0;--j) c.particular[j-1]+=c.l*cache.pivot[j-1]*c.particular[j];
            c.matrix={c.k-c.l*cache.left.front(),-c.l*cache.right.front(),-c.l*cache.left.back(),c.k-c.l*cache.right.back()};
            c.rhs[0]-=c.l*c.particular.front();c.rhs[1]-=c.l*c.particular.back();
        }
        scale[p_->endpoints[k][0]]+=c.k;scale[p_->endpoints[k][1]]+=c.k;
    }
    // A source or junction may connect only to device edges. It has no pipe
    // admittance; use a finite flow/head scale while preserving its exact row.
    for(const auto& devices:{&p_->pumps,&p_->resistance_valves}) for(const auto& d:*devices)
        for(int id:{d.up,d.down}) if(scale[id]==0) scale[id]=d.flow_scale/d.head_scale;
    for(double v:scale) require(v>0&&std::isfinite(v),"empty or invalid pressure row");
    std::vector<double> opening(p_->valves.size()),valve_r(p_->valves.size());
    for(std::size_t k=0;k<p_->valves.size();++k) {
        opening[k]=valve_opening(net_.nodes[p_->valves[k].node].valve,diag_.time+dt);
        valve_r[k]=opening[k]>0?p_->valves[k].resistance/(opening[k]*opening[k]):0;
        require(std::isfinite(valve_r[k]),"non-finite valve resistance");
    }
    std::vector<double> conductance(p_->resistance_valves.size()),edge_resistance(p_->resistance_valves.size());
    for(std::size_t k=0;k<p_->resistance_valves.size();++k) {
        const auto& v=net_.resistance_valves[p_->resistance_valves[k].index];
        conductance[k]=v.conductance_at(diag_.time+dt);
        edge_resistance[k]=conductance[k]>0?v.resistance/(conductance[k]*conductance[k]):0;
        require(std::isfinite(edge_resistance[k]),"non-finite resistance-valve coefficient");
    }
    std::vector<double> turbine_gate(p_->turbines.size()),turbine_load(p_->turbines.size());
    for(std::size_t k=0;k<p_->turbines.size();++k) {
        const auto& t=net_.turbines[p_->turbines[k].index];
        turbine_gate[k]=t.opening.at(diag_.time+dt);
        turbine_load[k]=t.electrical_torque.at(diag_.time+dt);
    }
    std::vector<Triplet> entries; entries.reserve(nu*8);
    Eigen::VectorXd condensation=Eigen::VectorXd::Zero(nu);
    auto evaluate=[&](const Eigen::VectorXd& x,Eigen::VectorXd& r,Sparse* jacobian) {
        r=Eigen::VectorXd::Zero(nu);entries.clear();double physical_ratio=0,flow_max=0,flow_res=0;
        if(jacobian) condensation.setZero();
        auto add=[&](int row,int col,double value) {if(jacobian) entries.emplace_back(row,col,value);};
        for(std::size_t i=0;i<nh;++i) {
            const auto& h=p_->heads[i];
            if(h.reservoir) {r[i]=x[i]-h.prescribed;add(int(i),int(i),1);}
            else {
                const auto& node=net_.nodes[h.node];
                r[i]=node.demand_at(diag_.time+dt,x[i])/scale[i];
                const double pressure=x[i]-node.elevation;
                // The positive branch is analytic. For the dry branch and
                // exactly at its corner choose zero slope, without smoothing
                // or clipping the physical square-root law.
                if(node.pressure_dependent_demand&&pressure>0)
                    add(int(i),int(i),node.demand_coefficient*node.demand_ramp.factor(diag_.time+dt)/(2*std::sqrt(pressure)*scale[i]));
            }
        }
        for(std::size_t k=0;k<blocks.size();++k) {
            auto& c=blocks[k];const auto ids=p_->endpoints[k];
            if(comp_) {
                const auto& q=jacobian ? c.q : c.trial;
                auto& t=c.factor;
                const std::size_t n=q.size()-1;
                // Linearized flow solution: dq = z + d0*dH_start + d1*dH_end.
                // Keep the uncondensed residual for merit and stopping checks.
                for(std::size_t j=0;j<=n;++j) {
                    const double w=(j==0||j==n)?1.:2.;
                    const double adj=(j>0?c.l*q[j-1]+c.plus[j]:c.b*x[ids[0]])
                                    +(j<n?c.l*q[j+1]+c.minus[j]:-c.b*x[ids[1]]);
                    const double z=adj-w*(c.k+c.g*std::abs(q[j]))*q[j];
                    flow_res=std::max(flow_res,std::abs(z));
                    if(jacobian) {
                        const double a=w*(c.k+2*c.g*std::abs(q[j]))-(j?c.l*t[j-1].u:0.);
                        require(a>0&&std::isfinite(a),"singular compensated flow block");
                        const double inv=1/a;
                        t[j]={(z+(j?c.l*t[j-1].z:0.))*inv,
                              (j?c.l*t[j-1].d0:c.b)*inv, j==n?-c.b*inv:0.,c.l*inv};
                    }
                }
                if(jacobian) for(std::size_t j=n;j-->0;) {
                    auto& col=t[j];
                    col.z+=col.u*t[j+1].z;col.d0+=col.u*t[j+1].d0;col.d1+=col.u*t[j+1].d1;
                }
                for(int side=0;side<2;++side) {
                    const int row=ids[side];if(p_->heads[row].reservoir)continue;
                    const std::size_t j=side?n:0;
                    const double a=(side?-1.:1.)/scale[row];
                    r[row]+=a*q[j];flow_max=std::max(flow_max,std::abs(q[j]));
                    if(jacobian) {
                        condensation[row]+=a*t[j].z;
                        add(row,ids[0],a*t[j].d0);
                        add(row,ids[1],a*t[j].d1);
                    }
                }
                continue;
            }
            for(int side=0;side<2;++side) {
                const int row=ids[side];if(p_->heads[row].reservoir) continue;
                const auto flow=inverse(k,c.matrix[2*side]*x[ids[0]]+c.matrix[2*side+1]*x[ids[1]]+c.rhs[side]);
                flow_max=std::max(flow_max,std::abs(flow.q));
                r[row]+=flow.q/scale[row];
                for(int col=0;col<2;++col) add(row,ids[col],flow.derivative*c.matrix[2*side+col]/scale[row]);
            }
        }
        for(std::size_t k=0;k<p_->valves.size();++k) {
            const auto& v=p_->valves[k];const double q=x[v.flow];
            flow_max=std::max(flow_max,std::abs(q));
            r[v.up]+=q/scale[v.up];add(v.up,v.flow,1/scale[v.up]);
            if(v.down>=0) {r[v.down]-=q/scale[v.down];add(v.down,v.flow,-1/scale[v.down]);}
            if(opening[k]==0) {r[v.flow]=q/v.flow_scale;add(v.flow,v.flow,1/v.flow_scale);}
            else {
                const double hd=v.down>=0?x[v.down]:net_.nodes[v.node].valve.outlet_head;
                r[v.flow]=valve_r[k]*q*std::abs(q)-x[v.up]+hd;
                add(v.flow,v.flow,2*valve_r[k]*std::abs(q));add(v.flow,v.up,-1);if(v.down>=0) add(v.flow,v.down,1);
            }
        }
        auto edge_continuity=[&](const Impl::Device& v,double q) {
            flow_max=std::max(flow_max,std::abs(q));
            if(!p_->heads[v.up].reservoir) {r[v.up]+=q/scale[v.up];add(v.up,v.flow,1/scale[v.up]);}
            if(!p_->heads[v.down].reservoir) {r[v.down]-=q/scale[v.down];add(v.down,v.flow,-1/scale[v.down]);}
        };
        for(const auto& v:p_->pumps) {
            const auto& p=net_.constant_speed_pumps[v.index];const double q=x[v.flow];
            const double gain=p.head_a0+q*(p.head_a1+p.head_a2*q);
            require(std::isfinite(q)&&std::isfinite(gain)&&(p.non_return||(q>=0&&(gain>=0||p.allow_negative_head_extrapolation))),
                    "constant-speed pump trial leaves its forward nonnegative-head domain");
            edge_continuity(v,q);
            const double residual=x[v.down]-x[v.up]-gain;
            const bool closed=p.non_return&&q/v.flow_scale<=residual/v.head_scale;
            // min(q/Qscale,r/Hscale)=0 is equivalent to the ideal
            // complementarity law. Trials may cross the active-set boundary;
            // no flow clipping or incompatible head equality is imposed.
            if(closed) {r[v.flow]=q/v.flow_scale;add(v.flow,v.flow,1/v.flow_scale);}
            else {
                r[v.flow]=residual/v.head_scale;
                add(v.flow,v.up,-1/v.head_scale);add(v.flow,v.down,1/v.head_scale);
                add(v.flow,v.flow,-(p.head_a1+2*p.head_a2*q)/v.head_scale);
            }
            const double flow_tol=1e-11+1e-9*v.flow_scale,head_tol=1e-8+1e-9*v.head_scale;
            if(p.non_return) physical_ratio=std::max({physical_ratio,std::max(0.,-q)/flow_tol,
                std::max(0.,-residual)/head_tol,std::min(std::abs(q)/flow_tol,std::abs(residual)/head_tol)});
            else physical_ratio=std::max(physical_ratio,std::abs(residual)/head_tol);
        }
        for(std::size_t k=0;k<p_->resistance_valves.size();++k) {
            const auto& v=p_->resistance_valves[k];const double q=x[v.flow];
            edge_continuity(v,q);
            if(conductance[k]==0) {
                r[v.flow]=q/v.flow_scale;add(v.flow,v.flow,1/v.flow_scale);
                physical_ratio=std::max(physical_ratio,std::abs(q)/(1e-11+1e-9*v.flow_scale));
            } else {
                const double residual=edge_resistance[k]*q*std::abs(q)-x[v.up]+x[v.down];
                r[v.flow]=residual/v.head_scale;
                add(v.flow,v.up,-1/v.head_scale);add(v.flow,v.down,1/v.head_scale);
                add(v.flow,v.flow,2*edge_resistance[k]*std::abs(q)/v.head_scale);
                physical_ratio=std::max(physical_ratio,std::abs(residual)/(1e-8+1e-9*v.head_scale));
            }
        }
        for(std::size_t k=0;k<p_->turbines.size();++k) {
            const auto& v=p_->turbines[k];const auto& t=net_.turbines[v.index];
            const auto& old=turbine_states_[k];const double q=x[v.flow],omega=x[v.omega];
            flow_max=std::max(flow_max,std::abs(q));
            require(std::isfinite(q)&&q>=-1e-12*v.flow_scale&&std::isfinite(omega)&&omega>0,
                    "turbine trial leaves the forward positive-speed quadrant");
            const double head=turbine_total_head(t,x[v.up],x[v.down],q,o.gravity);
            const auto map=evaluate_turbine(t,head,omega,turbine_gate[k],o.density,o.gravity);
            const double head_q=q*(1/(t.inlet_area*t.inlet_area)-1/(t.outlet_area*t.outlet_area))/o.gravity;
            r[v.up]+=q/scale[v.up];add(v.up,v.flow,1/scale[v.up]);
            r[v.down]-=q/scale[v.down];add(v.down,v.flow,-1/scale[v.down]);
            r[v.flow]=(q-map.flow)/v.flow_scale;
            add(v.flow,v.flow,(1-map.dflow_dhead*head_q)/v.flow_scale);
            add(v.flow,v.up,-map.dflow_dhead/v.flow_scale);
            add(v.flow,v.down,map.dflow_dhead/v.flow_scale);
            add(v.flow,v.omega,-map.dflow_domega/v.flow_scale);
            const auto balance=rotor_balance(t,old,omega,map.torque,turbine_load[k],dt);
            r[v.omega]=balance.torque_residual/v.torque_scale;
            add(v.omega,v.omega,(t.inertia/dt+.5*t.viscous_drag-.5*map.dtorque_domega)/v.torque_scale);
            add(v.omega,v.up,-.5*map.dtorque_dhead/v.torque_scale);
            add(v.omega,v.down,.5*map.dtorque_dhead/v.torque_scale);
            add(v.omega,v.flow,-.5*map.dtorque_dhead*head_q/v.torque_scale);
            require(std::isfinite(balance.energy_residual)&&std::isfinite(balance.energy_tolerance),
                    "non-finite turbine work/energy trial");
            // The initial torque scale remains useful for the linear system,
            // but can be too large for actual work near gate shut-off. Enforce
            // the unchanged physical acceptance tolerances inside Newton too.
            physical_ratio=std::max({physical_ratio,
                std::abs(q-map.flow)/(1e-11+1e-9*v.flow_scale),
                std::abs(balance.torque_residual)/(1e-8+1e-9*v.torque_scale),
                std::abs(balance.energy_residual)/balance.energy_tolerance});
        }
        for(std::size_t i=0;i<nh;++i) if(!p_->heads[i].reservoir)
            physical_ratio=std::max(physical_ratio,std::abs(r[i]*scale[i])/(1e-11+1e-9*flow_max));
        if(jacobian) {jacobian->resize(nu,nu);jacobian->setFromTriplets(entries.begin(),entries.end());jacobian->makeCompressed();}
        return std::max(physical_ratio,flow_res/(1e-11+1e-9*flow_max));
    };
    Eigen::VectorXd x(nu);for(std::size_t i=0;i<nu;++i) x[i]=p_->value[i];
    bool solved=false;int iterations=0;
    for(;iterations<60;++iterations) {
        Eigen::VectorXd residual;Sparse jacobian;const double physical_ratio=evaluate(x,residual,&jacobian);
        const double norm=residual.lpNorm<Eigen::Infinity>();require(std::isfinite(norm),"non-finite boundary residual");
        const double merit=std::max(norm/2e-10,physical_ratio);
        if(merit<1) {solved=true;break;}
        // The fixed TNET3 topology keeps structural zero entries for both methods.
        auto& lu=p_->lu;
        if(!p_->analyzed){lu.analyzePattern(jacobian);p_->analyzed=true;}
        lu.factorize(jacobian);require(lu.info()==Eigen::Success,"boundary Jacobian factorization failed");
        residual+=condensation;
        const Eigen::VectorXd change=lu.solve(-residual);
        require(lu.info()==Eigen::Success&&change.allFinite(),"boundary linear solve failed");
        require((jacobian*change+residual).lpNorm<Eigen::Infinity>()<=1e-9*(1+norm),"boundary linear residual exceeds tolerance");
        bool accepted=false;double damping=1;
        for(int j=0;j<30;++j,damping*=.5) {
            Eigen::VectorXd trial=x+damping*change,r;double trial_physical_ratio=0;
            if(!trial.allFinite()) continue;
            if(comp_) for(std::size_t k=0;k<blocks.size();++k) {
                auto& c=blocks[k];const auto ids=p_->endpoints[k];
                for(std::size_t j=0;j<c.q.size();++j) {
                    const auto& w=c.factor[j];
                    c.trial[j]=c.q[j]+damping*(w.z+w.d0*change[ids[0]]+w.d1*change[ids[1]]);
                }
            }
            // A full Newton trial may leave a turbine map's verified domain.
            // Reject the trial, not the entire step, and shorten its update.
            try {trial_physical_ratio=evaluate(trial,r,nullptr);} catch(const std::domain_error&) {
                if(p_->turbines.empty()&&p_->pumps.empty()) throw;
                continue;
            } catch(const std::runtime_error&) {
                if(p_->turbines.empty()&&p_->pumps.empty()) throw;
                continue;
            }
            const double trial_merit=std::max(r.lpNorm<Eigen::Infinity>()/2e-10,trial_physical_ratio);
            if(r.allFinite()&&(trial_merit<merit*(1-1e-4*damping)||trial_merit<1)) {
                if(comp_) for(auto& c:blocks) c.q.swap(c.trial);
                x=std::move(trial);accepted=true;
                if(trial_merit<1) solved=true;
                break;
            }
        }
        if(solved) {++iterations;break;}
        if(!accepted) {
            std::ostringstream message;message.precision(17);
            message<<"boundary line search failed; state and time were not advanced (t="
                   <<diag_.time<<" s, dt="<<dt<<" s)";
            require(false,message.str());
        }
    }
    require(solved,"boundary solve did not converge; state and time were not advanced");
    for(std::size_t i=0;i<nh;++i)
        require(o.allow_subvapor||x[i]>=o.vapor_head+net_.nodes[p_->heads[i].node].elevation-1e-8,
                "computed node pressure crosses vapor pressure; state and time were not advanced");
    auto next=states_;
    double max_characteristic=0,max_flow=0;
    for(std::size_t k=0;k<next.size();++k) {
        auto& s=next[k];const auto& c=blocks[k];const auto ids=p_->endpoints[k];const auto last=s.h.size()-1;
        s.h.front()=x[ids[0]];s.h.back()=x[ids[1]];
        if(comp_) {
            // Recover H by subtracting the two characteristics. Re-evaluate
            // both signed characteristic residuals without the Schur reduction.
            const auto& q=c.q;
            for(std::size_t j=0;j<=last;++j) {
                if(j&&j<last) s.h[j]=.5*(c.plus[j]-c.minus[j]+c.l*(q[j-1]-q[j+1]))/c.b;
                const double a=(c.k+c.g*std::abs(q[j]))*q[j];
                require(std::isfinite(s.h[j])&&std::isfinite(q[j]),"nonfinite compensated state");
                if(j) max_characteristic=std::max(max_characteristic,std::abs(a-c.l*q[j-1]+c.b*s.h[j]-c.plus[j]));
                if(j<last) max_characteristic=std::max(max_characteristic,std::abs(a-c.l*q[j+1]-c.b*s.h[j]-c.minus[j]));
                max_flow=std::max(max_flow,std::abs(q[j]));s.q_left[j]=s.q_right[j]=q[j];
                s.previous_velocity[j]=states_[k].q_left[j]/s.area;
            }
            continue;
        }
        const auto& cache=p_->cache[k];
        for(std::size_t j=1;j<last;++j) s.h[j]=c.particular[j-1]+cache.left[j-1]*s.h.front()+cache.right[j-1]*s.h.back();
        for(std::size_t j=0;j<=last;++j) {
            // The two interior right sides agree by the pressure equation.
            // Invert their mean once and check each characteristic separately.
            const double left=j>0?c.plus[j]-c.k*s.h[j]+c.l*s.h[j-1]:0;
            const double right=j<last?c.minus[j]+c.k*s.h[j]-c.l*s.h[j+1]:0;
            const double q=inverse(k,j==0?right:(j==last?left:.5*(left+right))).q;
            s.q_left[j]=s.q_right[j]=q;max_flow=std::max(max_flow,std::abs(q));
            const double g=q+lambda*dt*source(k,q);
            if(j>0) max_characteristic=std::max(max_characteristic,std::abs(g-(c.plus[j]-c.k*s.h[j]+c.l*s.h[j-1])));
            if(j<last) max_characteristic=std::max(max_characteristic,std::abs(g-(c.minus[j]+c.k*s.h[j]-c.l*s.h[j+1])));
            require(std::isfinite(s.h[j])&&std::isfinite(q),"non-finite reconstructed state");
            require(o.allow_subvapor||s.h[j]>=o.vapor_head+s.z[j]-1e-8,"computed pressure crosses vapor pressure; single-phase step was rejected without advancing state");
            s.previous_velocity[j]=states_[k].q_left[j]/s.area;
        }
    }
    // Independent junction continuity check using the reconstructed pipe flows.
    std::vector<double> balance(nh);
    for(std::size_t i=0;i<nh;++i) balance[i]=net_.nodes[p_->heads[i].node].demand_at(diag_.time+dt,x[i]);
    for(std::size_t k=0;k<next.size();++k) {
        balance[p_->endpoints[k][0]]+=next[k].q_right.front();
        balance[p_->endpoints[k][1]]-=next[k].q_left.back();
    }
    for(const auto& v:p_->valves) {balance[v.up]+=x[v.flow];if(v.down>=0) balance[v.down]-=x[v.flow];}
    for(const auto& v:p_->turbines) {balance[v.up]+=x[v.flow];balance[v.down]-=x[v.flow];}
    for(const auto& devices:{&p_->pumps,&p_->resistance_valves}) for(const auto& v:*devices) {
        balance[v.up]+=x[v.flow];balance[v.down]-=x[v.flow];max_flow=std::max(max_flow,std::abs(x[v.flow]));
    }
    double max_mass=0;
    for(std::size_t i=0;i<nh;++i) if(!p_->heads[i].reservoir) max_mass=std::max(max_mass,std::abs(balance[i]));
    const double tolerance=1e-11+1e-9*max_flow;
    require(max_characteristic<=tolerance,"reconstructed characteristic residual exceeds tolerance");
    require(max_mass<=tolerance,"reconstructed junction mass residual exceeds tolerance");
    auto next_turbines=turbine_states_;
    double max_turbine_flow=0,max_rotor_torque=0,max_rotor_energy=0;
    for(std::size_t k=0;k<p_->turbines.size();++k) {
        const auto& v=p_->turbines[k];const auto& t=net_.turbines[v.index];const auto& old=turbine_states_[k];
        auto& state=next_turbines[k];
        state.upstream_head=x[v.up];state.downstream_head=x[v.down];state.flow=x[v.flow];state.omega=x[v.omega];
        state.total_head=turbine_total_head(t,state.upstream_head,state.downstream_head,state.flow,o.gravity);
        state.gate=turbine_gate[k];state.electrical_torque=turbine_load[k];state.drag_torque=t.viscous_drag*state.omega;
        const auto map=evaluate_turbine(t,state.total_head,state.omega,state.gate,o.density,o.gravity);
        state.hydraulic_torque=map.torque;
        state.hydraulic_power=o.density*o.gravity*state.total_head*state.flow;
        state.shaft_power=state.hydraulic_torque*state.omega;
        state.electrical_power=state.electrical_torque*state.omega;state.drag_power=state.drag_torque*state.omega;
        state.kinetic_energy=.5*t.inertia*state.omega*state.omega;
        const auto rotor=rotor_balance(t,old,state.omega,state.hydraulic_torque,state.electrical_torque,dt);
        state.step_shaft_work=rotor.shaft_work;state.step_electrical_work=rotor.electrical_work;
        state.step_drag_work=rotor.drag_work;state.step_kinetic_energy_change=rotor.energy_change;
        state.rotor_energy_residual=rotor.energy_residual;
        const double flow_residual=std::abs(state.flow-map.flow);
        const double torque_residual=std::abs(rotor.torque_residual);
        require(std::isfinite(state.kinetic_energy)&&std::isfinite(state.hydraulic_power)&&std::isfinite(state.shaft_power)&&
                std::isfinite(state.electrical_power)&&std::isfinite(state.drag_power)&&std::isfinite(state.rotor_energy_residual),
                "non-finite reconstructed turbine state");
        require(flow_residual<=1e-11+1e-9*v.flow_scale,"turbine flow/map residual exceeds tolerance");
        require(torque_residual<=1e-8+1e-9*v.torque_scale,"turbine angular-momentum residual exceeds tolerance");
        require(std::abs(state.rotor_energy_residual)<=rotor.energy_tolerance,
                "turbine rotor work/energy residual exceeds tolerance");
        max_turbine_flow=std::max(max_turbine_flow,flow_residual);
        max_rotor_torque=std::max(max_rotor_torque,torque_residual);
        max_rotor_energy=std::max(max_rotor_energy,std::abs(state.rotor_energy_residual));
    }
    auto next_pumps=pump_states_,next_valves=valve_states_;
    double max_pump_head=0,max_closed_pump_flow=0,max_valve_head=0,max_closed_flow=0;
    auto reconstruct_device=[&](PrcDeviceState& state,const Impl::Device& v) {
        state.upstream_head=x[v.up];state.downstream_head=x[v.down];state.flow=x[v.flow];
        require(std::isfinite(state.upstream_head)&&std::isfinite(state.downstream_head)&&std::isfinite(state.flow),
                "non-finite reconstructed device state");
    };
    for(std::size_t k=0;k<p_->pumps.size();++k) {
        const auto& v=p_->pumps[k];const auto& p=net_.constant_speed_pumps[v.index];auto& state=next_pumps[k];
        reconstruct_device(state,v);
        const double gain=p.head_a0+state.flow*(p.head_a1+p.head_a2*state.flow);
        const double slack=state.downstream_head-state.upstream_head-gain;
        state.non_return_closed=p.non_return&&state.flow/v.flow_scale<=slack/v.head_scale;
        const double flow_tol=1e-11+1e-9*v.flow_scale,head_tol=1e-8+1e-9*v.head_scale;
        const double residual=state.non_return_closed?std::max(0.,-slack):std::abs(slack);
        require(state.flow>=(p.non_return?-flow_tol:0)&&(gain>=0||p.allow_negative_head_extrapolation)&&residual<=head_tol&&
                    (!state.non_return_closed||std::abs(state.flow)<=flow_tol),
                "constant-speed pump domain or head residual check failed");
        max_pump_head=std::max(max_pump_head,residual);
        if(state.non_return_closed) max_closed_pump_flow=std::max(max_closed_pump_flow,std::abs(state.flow));
    }
    for(std::size_t k=0;k<p_->resistance_valves.size();++k) {
        const auto& v=p_->resistance_valves[k];auto& state=next_valves[k];reconstruct_device(state,v);
        state.conductance=conductance[k];
        if(state.conductance==0) {
            require(std::abs(state.flow)<=1e-11+1e-9*v.flow_scale,"closed resistance-valve flow residual exceeds tolerance");
            max_closed_flow=std::max(max_closed_flow,std::abs(state.flow));
        } else {
            const double residual=std::abs(state.upstream_head-state.downstream_head-edge_resistance[k]*state.flow*std::abs(state.flow));
            require(residual<=1e-8+1e-9*v.head_scale,"resistance-valve head residual exceeds tolerance");
            max_valve_head=std::max(max_valve_head,residual);
        }
    }
    // Commit only after every nonlinear, characteristic, continuity and state check.
    Diagnostics next_diag=diag_;next_diag.time+=dt;next_diag.dt=dt;++next_diag.steps;
    next_diag.max_cfl=std::max(next_diag.max_cfl,max_cfl);
    next_diag.max_junction_residual=std::max(next_diag.max_junction_residual,max_mass);
    for(const auto& s:next) for(double h:s.h) {next_diag.min_head=std::min(next_diag.min_head,h);next_diag.max_head=std::max(next_diag.max_head,h);}
    for(std::size_t i=0;i<nh;++i) {next_diag.min_head=std::min(next_diag.min_head,x[i]);next_diag.max_head=std::max(next_diag.max_head,x[i]);}
    for(std::size_t i=0;i<nu;++i) p_->value[i]=x[i];
    states_=std::move(next);turbine_states_=std::move(next_turbines);
    pump_states_=std::move(next_pumps);valve_states_=std::move(next_valves);diag_=next_diag;
    prc_diag_.max_characteristic_residual=std::max(prc_diag_.max_characteristic_residual,max_characteristic);
    prc_diag_.max_turbine_flow_residual=std::max(prc_diag_.max_turbine_flow_residual,max_turbine_flow);
    prc_diag_.max_turbine_rotor_torque_residual=std::max(prc_diag_.max_turbine_rotor_torque_residual,max_rotor_torque);
    prc_diag_.max_turbine_rotor_energy_residual=std::max(prc_diag_.max_turbine_rotor_energy_residual,max_rotor_energy);
    prc_diag_.max_pump_head_residual=std::max(prc_diag_.max_pump_head_residual,max_pump_head);
    prc_diag_.max_closed_pump_flow_residual=std::max(prc_diag_.max_closed_pump_flow_residual,max_closed_pump_flow);
    prc_diag_.max_valve_head_residual=std::max(prc_diag_.max_valve_head_residual,max_valve_head);
    prc_diag_.max_closed_valve_flow_residual=std::max(prc_diag_.max_closed_valve_flow_residual,max_closed_flow);
    prc_diag_.last_newton_iterations=iterations;prc_diag_.global_unknowns=nu;
}
void PrcSolver::run(const Observer& observer) {
    if(observer) observer(diag_.time,states_,diag_);
    const double end=net_.options.duration,start=diag_.time;
    std::size_t index=0;
    while(diag_.time<end) {
        // Target times avoid accumulated rounding producing an unphysical tiny
        // final step (whose alpha could no longer resolve k-|ell| in double).
        const double target=std::min(end,start+(++index)*base_dt_);
        step(target-diag_.time);
        diag_.time=target;
        // Conservation diagnostics require every accepted step. File writers,
        // not the solver observer, apply output_every to displayed/saved rows.
        if(observer) observer(diag_.time,states_,diag_);
    }
}
}
