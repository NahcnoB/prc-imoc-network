#include "v50/model.hpp"
#include "v50/physics.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace v50 {
namespace {
void check(bool yes,const std::string& message) {if(!yes) throw std::runtime_error(message);}
Friction friction(const Options& o,const Pipe& p) {
    if(o.friction!=Friction::Legacy) return o.friction;
    if(p.friction_flag>=0 || p.friction_flag==-1) return Friction::Fixed;
    if(p.friction_flag==-2) return Friction::QuasiSteady;
    if(p.friction_flag==-3) return Friction::Brunone;
    throw std::runtime_error("Unsupported legacy friction selector in pipe "+std::to_string(p.id));
}
double lerp(double a,double b,double t) {return a+(b-a)*t;}
void extrema(const std::vector<PipeState>& states,Diagnostics& d) {
    for(const auto& s:states) for(std::size_t j=0;j<s.h.size();++j) {
        check(std::isfinite(s.h[j])&&std::isfinite(s.q_left[j])&&std::isfinite(s.q_right[j])&&std::isfinite(s.cavity[j]),"Non-finite solution in pipe "+std::to_string(s.id));
        d.min_head=std::min(d.min_head,s.h[j]);d.max_head=std::max(d.max_head,s.h[j]);
        d.max_cavity=std::max(d.max_cavity,s.cavity[j]);
    }
}
}
Solver::Solver(Network network):net_(std::move(network)) {
    validate_network(net_);
    check(net_.turbines.empty(),"Turbine edges require the PRC solver; explicit turbine coupling is not implemented");
    check(net_.constant_speed_pumps.empty()&&net_.resistance_valves.empty(),
          "Two-port constant-speed pumps and resistance valves require the PRC solver");
    for(const auto& n:net_.nodes)
        check(!n.pressure_dependent_demand&&!n.fixed_head_tank,
              "Pressure-dependent demands and declared frozen tanks require the PRC solver");
    if(net_.probe_pipe==0) net_.probe_pipe=net_.pipes.front().id;
    auto& o=net_.options;
    if(o.interpolation!=2) net_.warnings.push_back("Legacy MTYPE="+std::to_string(o.interpolation)+" is read as metadata; this solver uses corrected spatial MOC with physical wave speed (MTYPE=2). No wave-speed adjustment or temporal interpolation is applied.");
    std::unordered_map<int,const Node*> nodes;
    for(const auto& n:net_.nodes) nodes[n.id]=&n;
    base_dt_=std::numeric_limits<double>::infinity();
    for(auto& p:net_.pipes) {
        if(p.wave_speed==-1) p.wave_speed=std::sqrt(o.bulk_modulus/o.density/(1+o.bulk_modulus*p.diameter*(1-o.poisson*o.poisson)/(o.young_modulus*p.thickness)));
        base_dt_=std::min(base_dt_,p.length/(p.wave_speed*(p.reaches>0?p.reaches:o.reaches)));
    }
    if(o.dt>0) base_dt_=o.dt;
    // Only the current Zielke convolution requires a uniform final step.
    if(o.friction==Friction::Zielke&&o.duration>0) base_dt_=o.duration/std::ceil(o.duration/base_dt_-1e-12);
    for(const auto& p:net_.pipes) {
        PipeState s;s.id=p.id;s.area=p.area();s.speed=p.wave_speed;s.B=s.speed/(o.gravity*s.area);
        const int n=p.reaches>0?p.reaches:std::max(1,static_cast<int>(std::floor(p.length/(s.speed*base_dt_)+1e-10)));
        s.dx=p.length/n;
        check(s.speed*base_dt_/s.dx<=1+1e-10,"Explicit MOC needs dt <= shortest pipe travel time");
        s.h.resize(n+1);s.z.resize(n+1);s.q_left.assign(n+1,p.initial_flow);s.q_right=s.q_left;
        s.cavity.assign(n+1,0);s.cavity_rate.assign(n+1,0);
        s.previous_velocity.assign(n+1,p.initial_flow/s.area);s.velocity_changes.resize(n+1);
        const double u=p.initial_flow/s.area;
        if(p.friction_flag>=0) s.fixed_f=p.friction_flag;
        else if(u!=0) {
            s.fixed_f=(p.initial_head_start-p.initial_head_end)*2*o.gravity*p.diameter/(p.length*u*std::abs(u));
            check(s.fixed_f>=-1e-12,"Initial headloss opposes initial flow in pipe "+std::to_string(p.id));
            s.fixed_f=std::max(0.0,s.fixed_f);
        }
        for(int j=0;j<=n;++j) {
            const double t=static_cast<double>(j)/n;
            s.h[j]=lerp(p.initial_head_start,p.initial_head_end,t);
            s.z[j]=lerp(nodes.at(p.start_node)->elevation,nodes.at(p.end_node)->elevation,t);
            check(o.cavitation==Cavitation::None||s.h[j]>=o.vapor_head+s.z[j],"Initial head below vapor head requires a specified two-phase initial condition");
        }
        if(friction(o,p)==Friction::Zielke) check(std::abs(u)*p.diameter/o.viscosity<=2300,"Zielke kernel implemented here is laminar only (Re<=2300)");
        states_.push_back(std::move(s));
    }
    for(const auto& l:net_.leaks) {
        auto it=std::find_if(states_.begin(),states_.end(),[&](const auto& s){return s.id==l.pipe_id;});
        const auto j=static_cast<std::size_t>(std::lround(l.position*(it->h.size()-1)));
        check(j>0&&j+1<it->h.size(),"Leak maps to a boundary; increase reaches or reduce dt");
        net_.warnings.push_back("Leak in pipe "+std::to_string(l.pipe_id)+" placed at x="+std::to_string(j*it->dx)+" m; requested fraction="+std::to_string(l.position));
    }
    const auto nn=net_.nodes.size();node_cavity_.assign(nn,0);node_rate_.assign(nn,0);
    pump_alpha_.assign(nn,1);pump_flow_.assign(nn,0);
    for(std::size_t i=0;i<nn;++i) {
        const auto& n=net_.nodes[i];
        if(n.kind==NodeKind::Pump) {
            check(!n.starts.empty(),"Pump needs a downstream pipe; a terminal pump discharge head is not defined by the V50 record");
            pump_alpha_[i]=n.pump.scenario==3?0:1;
            for(const auto& p:net_.pipes) if(p.start_node==n.id) pump_flow_[i]=p.initial_flow;
        }
        if(n.kind==NodeKind::Valve) check(!n.ends.empty(),"Valve needs an upstream pipe; V50 outlet head defines its downstream external boundary");
    }
    extrema(states_,diag_);
}

void Solver::step(double dt) {
    const auto& o=net_.options;
    check(std::isfinite(dt)&&dt>0,"Time step must be finite and positive");
    if(o.friction==Friction::Zielke) check(std::abs(dt-base_dt_)<=1e-12*base_dt_,"Zielke history requires the configured fixed time step");
    auto next=states_;
    const std::size_t np=states_.size();
    std::vector<std::vector<double>> cp(np),cm(np),leaks(np);
    std::unordered_map<int,std::size_t> index;
    for(std::size_t k=0;k<np;++k) {
        index[states_[k].id]=k;
        leaks[k].assign(states_[k].h.size(),0);
    }
    for(const auto& l:net_.leaks) {
        const auto k=index.at(l.pipe_id);const auto j=static_cast<std::size_t>(std::lround(l.position*(states_[k].h.size()-1)));
        leaks[k][j]+=l.coefficient*l.area;
    }
    double cflmax=0;
    for(std::size_t k=0;k<np;++k) {
        const auto& p=net_.pipes[k];const auto& s=states_[k];const auto count=s.h.size();
        const double cfl=s.speed*dt/s.dx;cflmax=std::max(cflmax,cfl);
        check(cfl<=1+1e-10,"Explicit MOC CFL exceeds 1");
        const auto model=friction(o,p);
        std::vector<double> u(count),fl(count),fr(count);
        for(std::size_t j=0;j<count;++j) u[j]=.5*(s.q_left[j]+s.q_right[j])/s.area;
        for(std::size_t j=0;j<count;++j) {
            const auto lo=j==0?0:j-1,hi=std::min(j+1,count-1);
            const double gradient=(u[hi]-u[lo])/((hi-lo)*s.dx);
            const double re=std::abs(u[j])*p.diameter/o.viscosity;
            double extra=0;
            if(model==Friction::Brunone) extra=brunone_acceleration(u[j],s.previous_velocity[j],gradient,dt,s.speed,re,o.brunone_coefficient);
            if(model==Friction::Zielke) {
                check(re<=2300,"Zielke laminar model left its supported Reynolds-number range");
                extra=zielke_acceleration(s.velocity_changes[j],dt,p.diameter,o.viscosity);
            }
            auto acceleration=[&](double q) {
                const double v=q/s.area;
                const double f=model==Friction::Fixed?s.fixed_f:darcy_factor(std::abs(v)*p.diameter/o.viscosity,p.roughness/p.diameter);
                return f*v*std::abs(v)/(2*p.diameter)+extra;
            };
            fl[j]=acceleration(s.q_left[j]);fr[j]=acceleration(s.q_right[j]);
        }
        cp[k].resize(count);cm[k].resize(count);
        for(std::size_t j=1;j<count;++j)
            cp[k][j]=lerp(s.h[j],s.h[j-1],cfl)+s.B*lerp(s.q_left[j],s.q_right[j-1],cfl)
                -s.speed/o.gravity*dt*lerp(fl[j],fr[j-1],cfl);
        for(std::size_t j=0;j+1<count;++j)
            cm[k][j]=lerp(s.h[j],s.h[j+1],cfl)-s.B*lerp(s.q_right[j],s.q_left[j+1],cfl)
                +s.speed/o.gravity*dt*lerp(fr[j],fl[j+1],cfl);
        for(std::size_t j=1;j+1<count;++j) {
            const auto r=solve_storage(2/s.B,(cp[k][j]+cm[k][j])/s.B,0,s.cavity[j],s.cavity_rate[j],
                o.vapor_head+s.z[j],dt,o.cavity_weight,o.cavitation==Cavitation::DVCM,leaks[k][j],s.z[j],o.gravity);
            next[k].h[j]=r.head;next[k].cavity[j]=r.volume;next[k].cavity_rate[j]=r.rate;
            next[k].q_left[j]=(cp[k][j]-r.head)/s.B;next[k].q_right[j]=(r.head-cm[k][j])/s.B;
        }
    }
    double junction_residual=0;
    for(std::size_t ni=0;ni<net_.nodes.size();++ni) {
        const auto& node=net_.nodes[ni];
        if(node.kind==NodeKind::Junction||node.kind==NodeKind::Reservoir) {
            double adm=0,sum=0;
            for(int id:node.starts) {const auto k=index.at(id);adm+=1/states_[k].B;sum+=cm[k].front()/states_[k].B;}
            for(int id:node.ends) {const auto k=index.at(id);adm+=1/states_[k].B;sum+=cp[k].back()/states_[k].B;}
            StorageSolution r;
            if(node.kind==NodeKind::Reservoir) r={node.reservoir_head,0,0,0};
            else r=solve_storage(adm,sum,node.demand_at(diag_.time+dt),node_cavity_[ni],node_rate_[ni],o.vapor_head+node.elevation,dt,o.cavity_weight,o.cavitation==Cavitation::DVCM);
            node_cavity_[ni]=r.volume;node_rate_[ni]=r.rate;
            double balance=node.demand_at(diag_.time+dt);
            for(int id:node.starts) {
                const auto k=index.at(id);const double q=(r.head-cm[k].front())/states_[k].B;
                next[k].h.front()=r.head;next[k].q_left.front()=next[k].q_right.front()=q;
                next[k].cavity.front()=r.volume;next[k].cavity_rate.front()=r.rate;balance+=q;
            }
            for(int id:node.ends) {
                const auto k=index.at(id);const double q=(cp[k].back()-r.head)/states_[k].B;
                next[k].h.back()=r.head;next[k].q_left.back()=next[k].q_right.back()=q;
                next[k].cavity.back()=r.volume;next[k].cavity_rate.back()=r.rate;balance-=q;
            }
            if(node.kind==NodeKind::Junction) junction_residual=std::max(junction_residual,std::abs(balance-r.rate));
            continue;
        }
        // Independent vapor cavities on both sides of an inline device. For a
        // collapsed cavity enforce its discrete volume balance, not a clamp.
        const bool has_u=!node.ends.empty(),has_d=!node.starts.empty();
        const auto ku=has_u?index.at(node.ends.front()):0,kd=has_d?index.at(node.starts.front()):0;
        const double Bu=has_u?states_[ku].B:0,Bd=has_d?states_[kd].B:0;
        const double Cu=has_u?cp[ku].back():node.pump.suction_head;
        const double Cd=has_d?cm[kd].front():node.valve.outlet_head;
        const double hv=o.vapor_head+node.elevation;
        const double vu=has_u?states_[ku].cavity.back():0,vd=has_d?states_[kd].cavity.front():0;
        const double ru=has_u?states_[ku].cavity_rate.back():0,rd=has_d?states_[kd].cavity_rate.front():0;
        const double tu=(-vu/dt-(1-o.cavity_weight)*ru)/o.cavity_weight;
        const double td=(-vd/dt-(1-o.cavity_weight)*rd)/o.cavity_weight;
        double valve_r=0,opening=1;
        if(node.kind==NodeKind::Valve) {
            opening=valve_opening(node.valve,diag_.time+dt);
            const double q0=net_.pipes[ku].initial_flow;
            const double hu0=net_.pipes[ku].initial_head_end;
            const double hd0=has_d?net_.pipes[kd].initial_head_start:node.valve.outlet_head;
            check(q0!=0||opening==0,"Open valve with zero initial flow requires a specified loss coefficient");
            if(q0!=0) valve_r=(hu0-hd0)/(q0*std::abs(q0));
            check(valve_r>=0,"Initial valve headloss opposes initial flow");
            if(opening>0) valve_r/=opening*opening;
        }
        bool solved=false;
        for(int mask=0;mask<4&&!solved;++mask) {
            const bool au=mask&1,ad=mask&2;
            if((au&&!has_u)||(ad&&!has_d)||(mask&&o.cavitation==Cavitation::None)) continue;
            const double bu=au?0:Bu,bd=ad?0:Bd;
            const double cu=au?hv:Cu+Bu*tu,cd=ad?hv:Cd+Bd*td;
            double q=0,alpha=pump_alpha_[ni];
            if(node.kind==NodeKind::Valve) {
                if(opening==0) q=0;
                else if(bu+bd>0) q=resistance_flow(cu-cd,bu+bd,valve_r);
                else if(valve_r>0) q=std::copysign(std::sqrt(std::abs(cu-cd)/valve_r),cu-cd);
                else continue; // zero loss between two equal-head cavities is underdetermined
            } else {
                try {
                    const auto r=solve_pump(node.pump,cd-cu,bu+bd,pump_alpha_[ni],pump_flow_[ni],dt,diag_.time+dt,o.density,o.gravity);
                    q=r.flow;alpha=r.alpha;
                } catch(const std::runtime_error&) {if(mask==3) throw;continue;}
            }
            const double hu=cu-bu*q,hd=cd+bd*q;
            const double qu=has_u?(Cu-hu)/Bu:q,qd=has_d?(hd-Cd)/Bd:q;
            const double rateu=q-qu,rated=qd-q;
            const double volumeu=vu+dt*((1-o.cavity_weight)*ru+o.cavity_weight*rateu);
            const double volumed=vd+dt*((1-o.cavity_weight)*rd+o.cavity_weight*rated);
            if(o.cavitation==Cavitation::DVCM && ((has_u&&((au&&volumeu< -1e-14)||(!au&&hu<hv-1e-8))) ||
                (has_d&&((ad&&volumed< -1e-14)||(!ad&&hd<hv-1e-8))))) continue;
            if(has_u) {
                next[ku].h.back()=hu;next[ku].q_left.back()=qu;next[ku].q_right.back()=q;
                next[ku].cavity.back()=au?std::max(0.0,volumeu):0;next[ku].cavity_rate.back()=rateu;
            }
            if(has_d) {
                next[kd].h.front()=hd;next[kd].q_left.front()=q;next[kd].q_right.front()=qd;
                next[kd].cavity.front()=ad?std::max(0.0,volumed):0;next[kd].cavity_rate.front()=rated;
            }
            pump_alpha_[ni]=alpha;pump_flow_[ni]=q;solved=true;
        }
        check(solved,"Device cavity complementarity failed at node "+std::to_string(node.id)+"; reduce dt or inspect boundary data");
    }
    for(std::size_t k=0;k<np;++k) for(std::size_t j=0;j<states_[k].h.size();++j) {
        const double old=.5*(states_[k].q_left[j]+states_[k].q_right[j])/states_[k].area;
        const double current=.5*(next[k].q_left[j]+next[k].q_right[j])/states_[k].area;
        next[k].previous_velocity[j]=old;
        if(friction(o,net_.pipes[k])==Friction::Zielke) {
            check(std::abs(current)*net_.pipes[k].diameter/o.viscosity<=2300,"Zielke laminar kernel left Re<=2300 in the new state");
            next[k].velocity_changes[j].push_back(current-old);
        }
    }
    extrema(next,diag_);states_=std::move(next);
    diag_.time+=dt;diag_.dt=dt;++diag_.steps;diag_.max_cfl=std::max(diag_.max_cfl,cflmax);
    diag_.max_junction_residual=std::max(diag_.max_junction_residual,junction_residual);
}
void Solver::run(const Observer& observer) {
    if(observer) observer(diag_.time,states_,diag_);
    const double end=net_.options.duration;
    while(diag_.time<end-1e-12*std::max(1.0,end)) {
        step(std::min(base_dt_,end-diag_.time));
        if(std::abs(diag_.time-end)<1e-10*std::max(1.0,end)) diag_.time=end;
        if(observer) observer(diag_.time,states_,diag_);
    }
}
}
