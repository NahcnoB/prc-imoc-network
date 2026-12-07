#include "v50/moc_network.hpp"
#include "v50/prc.hpp"
#include <Eigen/SparseLU>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace v50 {
namespace {
using Vector=Eigen::VectorXd;
using Sparse=Eigen::SparseMatrix<double>;
using Triplet=Eigen::Triplet<double>;
void require(bool good,const std::string& message) {if(!good) throw std::runtime_error("MOC network: "+message);}
constexpr double nonlinear_tolerance=2e-11;
struct Inverse {double flow=0,derivative=1;};
Inverse inverse_source(double rhs,double coefficient) {
    require(std::isfinite(rhs)&&std::isfinite(coefficient)&&coefficient>=0,"non-finite characteristic source");
    // Stable inverse of q+c q|q|=rhs, including reverse flow and c=0.
    const double q=2*rhs/(1+std::sqrt(1+4*coefficient*std::abs(rhs)));
    return {q,1/(1+2*coefficient*std::abs(q))};
}
}
struct MocNetworkSolver::Impl {
    struct Port {int pipe=0,side=0;};
    struct Edge {int up=0,down=0,index=0,variable=0;bool pump=false;double hscale=1,qscale=1;};
    struct Characteristics {std::vector<double> plus,minus;double y=0,c=0;};
    std::vector<std::array<int,2>> endpoints;
    std::vector<std::vector<Port>> ports;
    std::vector<int> head_index;
    std::vector<double> flow_scale;
    std::vector<Edge> edges;
    Vector value;
    Eigen::SparseLU<Sparse> lu;
    bool analyzed=false;
    std::vector<int> previous_outer,previous_inner;
};
MocNetworkSolver::MocNetworkSolver(Network net):net_(std::move(net)),p_(std::make_unique<Impl>()) {
    validate_network(net_);
    require(net_.options.cavitation==Cavitation::None,"this MOC network baseline is single phase");
    require(net_.leaks.empty()&&net_.turbines.empty(),"interior leaks and turbines are outside this baseline");
    require(net_.options.friction==Friction::Fixed||net_.options.friction==Friction::Legacy,"only frozen Darcy friction is supported");
    for(const auto& n:net_.nodes) require(n.kind==NodeKind::Junction||n.kind==NodeKind::Reservoir,
        "legacy node pump/valve boundaries are unsupported; use two-port device edges");
    for(const auto& pipe:net_.pipes) require(pipe.friction_flag>=0||pipe.friction_flag==-1,"only fixed Darcy factors or -1 inference are supported");
    // Reuse the existing, verified snapshot preparation and fixed-friction
    // inference only. No PRC time-step, pressure assembly or Schur solve is used.
    PrcSolver initialization(net_);states_=initialization.state();net_.pipes=initialization.network().pipes;
    net_.probe_pipe=initialization.network().probe_pipe;
    std::unordered_map<int,int> nodes;
    const int nn=static_cast<int>(net_.nodes.size());
    p_->ports.resize(nn);p_->head_index.assign(nn,-1);p_->flow_scale.assign(nn,1e-4);node_heads_.resize(nn);
    for(int i=0;i<nn;++i) {
        const auto& n=net_.nodes[i];nodes[n.id]=i;
        node_heads_[i]=n.kind==NodeKind::Reservoir?n.reservoir_head:n.initial_head;
        p_->flow_scale[i]+=std::abs(n.demand);
    }
    base_dt_=std::numeric_limits<double>::infinity();
    for(std::size_t k=0;k<states_.size();++k) {
        const auto& pipe=net_.pipes[k];const auto& s=states_[k];
        const int u=nodes.at(pipe.start_node),d=nodes.at(pipe.end_node);p_->endpoints.push_back({u,d});
        p_->ports[u].push_back({static_cast<int>(k),0});p_->ports[d].push_back({static_cast<int>(k),1});
        node_heads_[u]=s.h.front();node_heads_[d]=s.h.back();
        p_->flow_scale[u]+=std::abs(pipe.initial_flow);p_->flow_scale[d]+=std::abs(pipe.initial_flow);
        base_dt_=std::min(base_dt_,s.dx/s.speed);
    }
    const double stable_dt=base_dt_;if(net_.options.dt>0) base_dt_=net_.options.dt;
    require(base_dt_<=stable_dt*(1+1e-12),"configured dt exceeds the physical CFL <= 1 limit");
    std::vector<bool> coupled(nn,false);
    for(const auto& p:net_.constant_speed_pumps) {
        coupled[nodes.at(p.upstream_node)]=coupled[nodes.at(p.downstream_node)]=true;
        require(p.head_a2<=0&&(p.head_a1<0||p.head_a2<0),"pump must admit a locally decreasing forward branch");
        if(p.initial_flow>0) require(p.head_a1+2*p.head_a2*p.initial_flow<0,"initial pump flow is not on the locally decreasing branch");
        else if(p.non_return) require(p.head_a1<=0,"shutoff of a nonmonotone pump curve is ambiguous");
    }
    for(const auto& v:net_.resistance_valves) coupled[nodes.at(v.upstream_node)]=coupled[nodes.at(v.downstream_node)]=true;
    std::vector<double> value;
    for(int i=0;i<nn;++i) {
        require(std::isfinite(node_heads_[i]),"initial node head missing");
        if(coupled[i]&&net_.nodes[i].kind!=NodeKind::Reservoir) {p_->head_index[i]=static_cast<int>(value.size());value.push_back(node_heads_[i]);}
        if(!coupled[i]&&net_.nodes[i].kind!=NodeKind::Reservoir) require(!p_->ports[i].empty(),"isolated ordinary junction");
    }
    auto add_edge=[&](int up,int down,int index,bool pump,double flow) {
        Impl::Edge e;e.up=nodes.at(up);e.down=nodes.at(down);e.index=index;e.pump=pump;e.variable=static_cast<int>(value.size());
        e.qscale=std::max(1e-4,std::abs(flow));e.hscale=std::max(1.,std::abs(node_heads_[e.up]-node_heads_[e.down]));
        p_->flow_scale[e.up]+=std::abs(flow);p_->flow_scale[e.down]+=std::abs(flow);
        p_->edges.push_back(e);value.push_back(flow);
    };
    for(std::size_t i=0;i<net_.constant_speed_pumps.size();++i) {
        const auto& p=net_.constant_speed_pumps[i];add_edge(p.upstream_node,p.downstream_node,static_cast<int>(i),true,p.initial_flow);
        const auto& s=initialization.pump_state()[i];pumps_.push_back({s.id,s.upstream_head,s.downstream_head,s.flow,s.conductance,s.non_return_closed});
    }
    for(std::size_t i=0;i<net_.resistance_valves.size();++i) {
        const auto& v=net_.resistance_valves[i];add_edge(v.upstream_node,v.downstream_node,static_cast<int>(i),false,v.initial_flow);
        const auto& s=initialization.resistance_valve_state()[i];valves_.push_back({s.id,s.upstream_head,s.downstream_head,s.flow,s.conductance,s.non_return_closed});
    }
    p_->value=Eigen::Map<Vector>(value.data(),static_cast<Eigen::Index>(value.size()));
    moc_diag_.global_unknowns=value.size();diag_=initialization.diagnostics();
    net_.warnings.push_back("Conventional MOC uses physical characteristic-foot linear interpolation at CFL <= 1, crossed trapezoidal fixed-Darcy source quadrature, explicit interiors and local ordinary-junction solves. Only device-coupled boundary heads/flows enter a small sparse nonlinear system. The source-bearing/interpolated physical-storage residual is reported, not assumed zero.");
}
MocNetworkSolver::~MocNetworkSolver()=default;

void MocNetworkSolver::step(double dt) {
    require(std::isfinite(dt)&&dt>0&&std::isfinite(diag_.time+dt)&&diag_.time+dt>diag_.time,"invalid time step");
    const double time=diag_.time+dt;const int nn=static_cast<int>(net_.nodes.size());
    std::vector<Impl::Characteristics> coefficients(states_.size());double max_cfl=0;
    // Interpolate old H and Q at x_i +/- a dt. Darcy is evaluated from that
    // interpolated foot flow, not by interpolating the nonlinear source itself.
    for(std::size_t k=0;k<states_.size();++k) {
        const auto& s=states_[k];const auto& pipe=net_.pipes[k];auto& c=coefficients[k];const std::size_t N=s.h.size()-1;
        double alpha=s.speed*dt/s.dx;max_cfl=std::max(max_cfl,alpha);
        require(std::isfinite(alpha)&&alpha<=1+1e-12,"step exceeds physical CFL <= 1; state and time unchanged");
        if(alpha>1) alpha=1; // roundoff at the exactly aligned characteristic only
        c.y=1/s.B;c.c=.5*dt*s.fixed_f/(2*pipe.diameter*s.area);c.plus.resize(N+1);c.minus.resize(N+1);
        for(std::size_t i=1;i<=N;++i) {
            const double h=(1-alpha)*s.h[i]+alpha*s.h[i-1],q=(1-alpha)*s.q_left[i]+alpha*s.q_right[i-1];
            c.plus[i]=q+c.y*h-c.c*q*std::abs(q);
        }
        for(std::size_t i=0;i<N;++i) {
            const double h=(1-alpha)*s.h[i]+alpha*s.h[i+1],q=(1-alpha)*s.q_right[i]+alpha*s.q_left[i+1];
            c.minus[i]=q-c.y*h-c.c*q*std::abs(q);
        }
    }
    auto port=[&](const Impl::Port& p,double head) {
        const auto& c=coefficients[p.pipe];const auto N=states_[p.pipe].h.size()-1;
        return inverse_source(c.y*head+(p.side==0?c.minus[0]:-c.plus[N]),c.c);
    };
    auto node_equation=[&](int node,double head) {
        const auto& n=net_.nodes[node];double r=n.demand_at(time,head),derivative=0;
        if(n.pressure_dependent_demand&&head>n.elevation)
            derivative=.5*n.demand_coefficient*n.demand_ramp.factor(time)/std::sqrt(head-n.elevation);
        for(const auto& p:p_->ports[node]) {const auto f=port(p,head);r+=f.flow;derivative+=f.derivative*coefficients[p.pipe].y;}
        return std::make_pair(r,derivative);
    };
    auto next_heads=node_heads_;int maximum_iterations=0;double maximum_boundary=0,maximum_linear=0;
    // Ordinary nodes are independent in explicit MOC. Do not burden the
    // baseline with a global pressure solve when no device connects them.
    for(int node=0;node<nn;++node) if(p_->head_index[node]<0&&net_.nodes[node].kind!=NodeKind::Reservoir) {
        double h=next_heads[node];bool solved=false;
        for(int iteration=0;iteration<40;++iteration) {
            const auto f=node_equation(node,h);const double norm=std::abs(f.first)/p_->flow_scale[node];
            require(std::isfinite(norm)&&std::isfinite(f.second)&&f.second>0,"invalid ordinary-junction scalar equation");
            if(norm<=nonlinear_tolerance) {solved=true;maximum_iterations=std::max(maximum_iterations,iteration);maximum_boundary=std::max(maximum_boundary,norm);break;}
            const double change=-f.first/f.second;bool accepted=false;
            for(double factor=1;factor>=1./4096;factor*=.5) {
                const double trial=h+factor*change;const auto next=node_equation(node,trial);
                if(std::isfinite(next.first)&&(std::abs(next.first)<std::abs(f.first)*(1-1e-4*factor)||std::abs(next.first)/p_->flow_scale[node]<=nonlinear_tolerance)) {
                    h=trial;accepted=true;break;
                }
            }
            require(accepted,"ordinary-junction Newton line search failed; state unchanged");
        }
        require(solved,"ordinary-junction solve did not converge; state unchanged");next_heads[node]=h;
    }
    Vector x=p_->value;const int nu=static_cast<int>(x.size());
    auto head=[&](const Vector& v,int node){return p_->head_index[node]<0?next_heads[node]:v[p_->head_index[node]];};
    auto boundary_system=[&](const Vector& v,Vector& residual,Sparse* jac) {
        residual.setZero(nu);std::vector<Triplet> entries;
        auto add=[&](int row,int col,double a){if(jac&&row>=0&&col>=0) entries.emplace_back(row,col,a);};
        for(int node=0;node<nn;++node) if(p_->head_index[node]>=0) {
            const int row=p_->head_index[node];const auto f=node_equation(node,v[row]);
            residual[row]=f.first/p_->flow_scale[node];add(row,row,f.second/p_->flow_scale[node]);
        }
        for(const auto& e:p_->edges) {
            const double q=v[e.variable],hu=head(v,e.up),hd=head(v,e.down);
            const int u=p_->head_index[e.up],d=p_->head_index[e.down];
            if(u>=0) {residual[u]+=q/p_->flow_scale[e.up];add(u,e.variable,1/p_->flow_scale[e.up]);}
            if(d>=0) {residual[d]-=q/p_->flow_scale[e.down];add(d,e.variable,-1/p_->flow_scale[e.down]);}
            if(e.pump) {
                const auto& p=net_.constant_speed_pumps[e.index];const double slack=hd-hu-p.head_a0-q*(p.head_a1+p.head_a2*q);
                const bool closed=p.non_return&&q/e.qscale<=slack/e.hscale;
                if(closed) {residual[e.variable]=q/e.qscale;add(e.variable,e.variable,1/e.qscale);}
                else {residual[e.variable]=slack/e.hscale;add(e.variable,u,-1/e.hscale);add(e.variable,d,1/e.hscale);add(e.variable,e.variable,-(p.head_a1+2*p.head_a2*q)/e.hscale);}
            } else {
                const auto& valve=net_.resistance_valves[e.index];const double k=valve.conductance_at(time);
                if(k==0) {residual[e.variable]=q/e.qscale;add(e.variable,e.variable,1/e.qscale);}
                else {
                    const double denominator=std::max(k*k*e.hscale,valve.resistance*e.qscale*e.qscale);
                    residual[e.variable]=(valve.resistance*q*std::abs(q)-k*k*(hu-hd))/denominator;
                    add(e.variable,u,-k*k/denominator);add(e.variable,d,k*k/denominator);add(e.variable,e.variable,2*valve.resistance*std::abs(q)/denominator);
                }
            }
        }
        if(jac) {jac->resize(nu,nu);jac->setFromTriplets(entries.begin(),entries.end());jac->makeCompressed();}
    };
    if(nu) {
        bool solved=false;
        for(int iteration=0;iteration<50;++iteration) {
            Vector residual;Sparse jac;boundary_system(x,residual,&jac);const double norm=residual.lpNorm<Eigen::Infinity>();
            require(std::isfinite(norm),"non-finite device boundary residual");
            // Factor even for a zero residual: an isolated device-only head
            // must not be silently accepted as an arbitrary free parameter.
            std::vector<int> outer(jac.outerIndexPtr(),jac.outerIndexPtr()+jac.outerSize()+1),inner(jac.innerIndexPtr(),jac.innerIndexPtr()+jac.nonZeros());
            if(!p_->analyzed||outer!=p_->previous_outer||inner!=p_->previous_inner) {
                p_->lu.analyzePattern(jac);p_->previous_outer=std::move(outer);p_->previous_inner=std::move(inner);p_->analyzed=true;
            }
            p_->lu.factorize(jac);require(p_->lu.info()==Eigen::Success,"device boundary Jacobian singular");
            if(norm<=nonlinear_tolerance) {solved=true;maximum_boundary=std::max(maximum_boundary,norm);maximum_iterations=std::max(maximum_iterations,iteration);break;}
            const Vector change=p_->lu.solve(-residual);require(p_->lu.info()==Eigen::Success&&change.allFinite(),"device boundary linear solve failed");
            const double lr=(jac*change+residual).lpNorm<Eigen::Infinity>();maximum_linear=std::max(maximum_linear,lr);
            require(lr<=1e-9*(1+norm),"device boundary linear residual exceeds tolerance");
            bool accepted=false;
            for(double factor=1;factor>=1./4096;factor*=.5) {
                Vector trial=x+factor*change,rr;boundary_system(trial,rr,nullptr);const double rnorm=rr.lpNorm<Eigen::Infinity>();
                if(std::isfinite(rnorm)&&(rnorm<norm*(1-1e-4*factor)||rnorm<=nonlinear_tolerance)) {x=std::move(trial);accepted=true;break;}
            }
            require(accepted,"device boundary line search failed; state unchanged");
        }
        require(solved,"device boundary Newton did not converge; state unchanged");
    }
    for(int node=0;node<nn;++node) if(p_->head_index[node]>=0) next_heads[node]=x[p_->head_index[node]];
    auto next=states_;double max_characteristic=0,max_flow=0,storage=0,external=0;
    double min_head=std::numeric_limits<double>::infinity(),max_head=-min_head;
    for(std::size_t k=0;k<next.size();++k) {
        auto& s=next[k];const auto& old=states_[k];const auto& c=coefficients[k];const std::size_t N=s.h.size()-1;
        s.h.front()=next_heads[p_->endpoints[k][0]];s.h.back()=next_heads[p_->endpoints[k][1]];
        for(std::size_t i=1;i<N;++i) s.h[i]=(c.plus[i]-c.minus[i])/(2*c.y);
        for(std::size_t i=0;i<=N;++i) {
            const double rhs=i==0?c.minus[i]+c.y*s.h[i]:(i==N?c.plus[i]-c.y*s.h[i]:.5*(c.plus[i]+c.minus[i]));
            const double q=inverse_source(rhs,c.c).flow;const double g=q+c.c*q*std::abs(q);
            s.q_left[i]=s.q_right[i]=q;s.previous_velocity[i]=old.q_left[i]/s.area;
            if(i>0) max_characteristic=std::max(max_characteristic,std::abs(g+c.y*s.h[i]-c.plus[i]));
            if(i<N) max_characteristic=std::max(max_characteristic,std::abs(g-c.y*s.h[i]-c.minus[i]));
            require(std::isfinite(s.h[i])&&std::isfinite(q),"non-finite reconstructed state");
            require(net_.options.allow_subvapor||s.h[i]>=s.z[i]+net_.options.vapor_head-1e-8,"pressure crosses vapor pressure; single-phase step rejected");
            max_flow=std::max(max_flow,std::abs(q));min_head=std::min(min_head,s.h[i]);max_head=std::max(max_head,s.h[i]);
            if(i<N) storage+=net_.options.gravity*s.area*s.dx/(2*s.speed*s.speed)*((s.h[i]-old.h[i])+(s.h[i+1]-old.h[i+1]));
        }
        external+=.5*dt*(old.q_right.front()+s.q_right.front()-old.q_left.back()-s.q_left.back());
    }
    auto new_pumps=pumps_,new_valves=valves_;std::vector<double> balance(nn);
    for(int node=0;node<nn;++node) {
        balance[node]=net_.nodes[node].demand_at(time,next_heads[node]);
        min_head=std::min(min_head,next_heads[node]);max_head=std::max(max_head,next_heads[node]);
        require(std::isfinite(next_heads[node])&&(net_.options.allow_subvapor||next_heads[node]>=net_.nodes[node].elevation+net_.options.vapor_head-1e-8),"device-only node below vapor pressure");
    }
    for(std::size_t k=0;k<next.size();++k) {balance[p_->endpoints[k][0]]+=next[k].q_right.front();balance[p_->endpoints[k][1]]-=next[k].q_left.back();}
    for(const auto& e:p_->edges) {
        auto& state=e.pump?new_pumps[e.index]:new_valves[e.index];state.upstream_head=next_heads[e.up];state.downstream_head=next_heads[e.down];state.flow=x[e.variable];
        const double q=state.flow;balance[e.up]+=q;balance[e.down]-=q;max_flow=std::max(max_flow,std::abs(q));
        if(e.pump) {
            const auto& p=net_.constant_speed_pumps[e.index];const double gain=p.head_a0+q*(p.head_a1+p.head_a2*q),slack=state.downstream_head-state.upstream_head-gain;
            const double qt=1e-11+1e-9*e.qscale,ht=1e-8+1e-9*e.hscale;
            require(q>=-qt,"pump reversed beyond supported forward branch");
            if(q>qt) require(p.head_a1+2*p.head_a2*q<0,"pump left its locally decreasing branch");
            else if(p.non_return) require(p.head_a1<=0,"shutoff of a nonmonotone pump is ambiguous");
            require(p.allow_negative_head_extrapolation||gain>=-ht,"negative pump head requires explicit reference compatibility option");
            require(p.non_return?(slack>=-ht&&(q<=qt||std::abs(slack)<=ht)):std::abs(slack)<=ht,"pump endpoint law failed");
            state.non_return_closed=p.non_return&&q<=qt;
        } else {
            const auto& v=net_.resistance_valves[e.index];state.conductance=v.conductance_at(time);
            if(state.conductance==0) require(std::abs(q)<=1e-11+1e-9*e.qscale,"closed-valve flow residual too large");
            else {
                const double loss=v.resistance*q*std::abs(q)/(state.conductance*state.conductance);
                require(std::isfinite(loss)&&std::abs(state.upstream_head-state.downstream_head-loss)<=1e-8+1e-9*e.hscale,"open-valve head residual too large");
            }
        }
    }
    double junction=0;for(int node=0;node<nn;++node) if(net_.nodes[node].kind!=NodeKind::Reservoir) junction=std::max(junction,std::abs(balance[node]));
    const double tolerance=1e-11+1e-9*max_flow;
    require(junction<=tolerance,"reconstructed junction residual exceeds tolerance");
    require(max_characteristic<=tolerance,"reconstructed characteristic residual exceeds tolerance");
    // Crossed characteristic-source quadrature and fractional-foot spatial
    // interpolation do not promise exact physical trapezoidal storage balance.
    const double storage_residual=storage-external;
    require(std::isfinite(storage_residual),"non-finite physical volume residual");
    p_->value=std::move(x);node_heads_=std::move(next_heads);states_=std::move(next);pumps_=std::move(new_pumps);valves_=std::move(new_valves);
    diag_.time=time;diag_.dt=dt;diag_.max_cfl=max_cfl;diag_.max_junction_residual=junction;diag_.min_head=min_head;diag_.max_head=max_head;++diag_.steps;
    moc_diag_.max_characteristic_residual=max_characteristic;moc_diag_.max_boundary_scaled_residual=maximum_boundary;moc_diag_.max_linear_scaled_residual=maximum_linear;
    moc_diag_.last_newton_iterations=maximum_iterations;moc_diag_.physical_storage_change=storage;moc_diag_.integrated_external_inflow=external;
    moc_diag_.physical_storage_residual=storage_residual;moc_diag_.cumulative_storage_residual+=storage_residual;
}
void MocNetworkSolver::run(const Observer& observer) {
    if(observer) observer(diag_.time,states_,diag_);
    while(diag_.time<net_.options.duration) {
        const double remaining=net_.options.duration-diag_.time;if(remaining<=1e-13*std::max(1.,net_.options.duration)) break;
        step(std::min(base_dt_,remaining));
        if(observer&&(diag_.steps%static_cast<std::size_t>(net_.options.output_every)==0||diag_.time>=net_.options.duration)) observer(diag_.time,states_,diag_);
    }
}
}
