#include "v50/gl2.hpp"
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
void require(bool ok,const std::string& s) {if(!ok) throw std::runtime_error("GL2/FV: "+s);}
constexpr double newton_tolerance=2e-11;
constexpr int max_iterations=25;
}
struct Gl2Solver::Impl {
    struct Head {int variable=-1,node=-1;double capacity=0,prescribed=0,elevation=0,scale=1;};
    struct Cell {int left=0,right=0,variable=0;double beta_dx=0,gamma=0,capacity=0;};
    struct Edge {int up=0,down=0,variable=0,index=0;bool pump=false;double hscale=1,qscale=1;};
    std::vector<Head> heads;
    std::vector<Cell> cells;
    std::vector<Edge> edges;
    std::vector<std::vector<int>> pipe_heads,pipe_cells;
    std::vector<int> algebraic;
    Vector value,mass,scale;
    Eigen::SparseLU<Sparse> stage_lu;
    bool analyzed=false;
    std::vector<int> previous_outer,previous_inner;
    int stages=2;
    std::array<double,4> a{};
    std::array<double,2> b{},c{};
    double head(const Vector& x,int h) const {
        return heads[h].variable<0?heads[h].prescribed:x[heads[h].variable];
    }
    // Differential rows hold an unscaled physical RHS; algebraic rows hold
    // their physical boundary residual. The Jacobian has the same convention.
    void evaluate(const Network& net,const Vector& x,double time,Vector& f,
                  std::vector<Triplet>* jac=nullptr,std::vector<double>* all_flux=nullptr) const {
        f.setZero(value.size());
        std::vector<double> flux(heads.size());
        auto add=[&](int row,int col,double v){if(jac&&row>=0&&col>=0) jac->emplace_back(row,col,v);};
        for(std::size_t h=0;h<heads.size();++h) {
            const auto& item=heads[h];
            if(item.node>=0) {
                const auto& n=net.nodes[item.node]; const double H=head(x,static_cast<int>(h));
                flux[h]-=n.demand_at(time,H);
                if(n.pressure_dependent_demand&&H>n.elevation)
                    add(item.variable,item.variable,-.5*n.demand_coefficient*n.demand_ramp.factor(time)/std::sqrt(H-n.elevation));
            }
        }
        for(const auto& cell:cells) {
            const double q=x[cell.variable];
            flux[cell.left]-=q;flux[cell.right]+=q;
            add(heads[cell.left].variable,cell.variable,-1);
            add(heads[cell.right].variable,cell.variable,1);
            f[cell.variable]=-cell.beta_dx*(head(x,cell.right)-head(x,cell.left))-cell.gamma*q*std::abs(q);
            add(cell.variable,heads[cell.left].variable,cell.beta_dx);
            add(cell.variable,heads[cell.right].variable,-cell.beta_dx);
            add(cell.variable,cell.variable,-2*cell.gamma*std::abs(q));
        }
        for(const auto& edge:edges) {
            const double hu=head(x,edge.up),hd=head(x,edge.down),q=x[edge.variable];
            flux[edge.up]-=q;flux[edge.down]+=q;
            add(heads[edge.up].variable,edge.variable,-1);
            add(heads[edge.down].variable,edge.variable,1);
            if(edge.pump) {
                const auto& p=net.constant_speed_pumps[edge.index];
                const double slack=hd-hu-p.head_a0-q*(p.head_a1+p.head_a2*q);
                // Piecewise active-set residual, with equal dimensionless
                // flow/head weights. Final complementarity is checked too.
                const bool shut=p.non_return&&q/edge.qscale<=slack/edge.hscale;
                if(shut) {f[edge.variable]=q/edge.qscale;add(edge.variable,edge.variable,1/edge.qscale);}
                else {
                    f[edge.variable]=slack/edge.hscale;
                    add(edge.variable,heads[edge.up].variable,-1/edge.hscale);
                    add(edge.variable,heads[edge.down].variable,1/edge.hscale);
                    add(edge.variable,edge.variable,-(p.head_a1+2*p.head_a2*q)/edge.hscale);
                }
            } else {
                const auto& v=net.resistance_valves[edge.index];const double k=v.conductance_at(time);
                require(std::isfinite(k)&&k>=0,"invalid valve conductance");
                if(k==0) {f[edge.variable]=q/edge.qscale;add(edge.variable,edge.variable,1/edge.qscale);}
                else {
                    // Scaling avoids 1/k^2 overflow near a closing valve.
                    const double denom=std::max(k*k*edge.hscale,v.resistance*edge.qscale*edge.qscale);
                    f[edge.variable]=(k*k*(hu-hd)-v.resistance*q*std::abs(q))/denom;
                    add(edge.variable,heads[edge.up].variable,k*k/denom);
                    add(edge.variable,heads[edge.down].variable,-k*k/denom);
                    add(edge.variable,edge.variable,-2*v.resistance*std::abs(q)/denom);
                }
            }
        }
        for(std::size_t h=0;h<heads.size();++h) if(heads[h].variable>=0) f[heads[h].variable]=flux[h];
        if(all_flux) *all_flux=std::move(flux);
    }
    void check_algebraic_regularity(const Network& net,const Vector& x,double time) const {
        const int na=static_cast<int>(algebraic.size());if(!na) return;
        std::vector<int> local(value.size(),-1);
        for(int i=0;i<na;++i) local[algebraic[i]]=i;
        Vector f;std::vector<Triplet> full;evaluate(net,x,time,f,&full);
        std::vector<Triplet> entries;
        for(const auto& e:full) if(local[e.row()]>=0&&local[e.col()]>=0)
            entries.emplace_back(local[e.row()],local[e.col()],e.value()/scale[e.row()]);
        Sparse j(na,na);j.setFromTriplets(entries.begin(),entries.end());Eigen::SparseLU<Sparse> lu;lu.compute(j);
        require(lu.info()==Eigen::Success,
            "algebraic boundary Jacobian is singular: isolated zero-storage node, zero-flow open device, or nonregular branch");
    }
    void check_branch(const Network& net,const Vector& x,double time) const {
        require(x.allFinite(),"non-finite state");
        for(const auto& edge:edges) if(edge.pump) {
            const auto& p=net.constant_speed_pumps[edge.index]; const double q=x[edge.variable];
            const double gain=p.head_a0+q*(p.head_a1+p.head_a2*q);
            const double slack=head(x,edge.down)-head(x,edge.up)-gain;
            const double qt=1e-11+1e-9*edge.qscale,ht=1e-8+1e-9*edge.hscale;
            require(q>=-qt,"pump reversed beyond supported forward-flow branch");
            if(q>qt) require(p.head_a1+2*p.head_a2*q<0,
                "open pump left its locally decreasing forward branch");
            else if(p.non_return) require(p.head_a1<=0,
                "shutoff of a nonmonotone pump curve has ambiguous branches and is unsupported");
            require(p.allow_negative_head_extrapolation||gain>=-ht,"negative pump head needs explicit reference compatibility option");
            require(p.non_return?(slack>=-ht&&(q<=qt||std::abs(slack)<=ht)):std::abs(slack)<=ht,
                    "pump endpoint/stage constraint failed");
        }
        for(const auto& h:heads) {
            const double H=h.variable<0?h.prescribed:x[h.variable];
            require(std::isfinite(H),"non-finite head");
            require(net.options.allow_subvapor||H>=h.elevation+net.options.vapor_head-1e-8,
                    "pressure crosses vapor pressure; single-phase step rejected");
        }
        check_algebraic_regularity(net,x,time);
    }
};

Gl2Solver::Gl2Solver(Network network,Gl2Method method):net_(std::move(network)),method_(method),p_(std::make_unique<Impl>()) {
    validate_network(net_);const auto& o=net_.options;
    require(o.cavitation==Cavitation::None,"only single-phase flow is supported");
    require(net_.leaks.empty()&&net_.turbines.empty(),"leaks and turbines are not implemented in this FV milestone");
    require(o.friction==Friction::Fixed||o.friction==Friction::Legacy,"only frozen Darcy friction is implemented");
    p_->stages=method==Gl2Method::ImplicitMidpoint?1:2;
    if(p_->stages==1) {p_->a={.5,0,0,0};p_->b={1,0};p_->c={.5,0};}
    else {const double s=std::sqrt(3.)/6;p_->a={.25,.25-s,.25+s,.25};p_->b={.5,.5};p_->c={.5-s,.5+s};}
    std::unordered_map<int,int> nodes;
    std::vector<double> initial_heads;
    for(std::size_t i=0;i<net_.nodes.size();++i) {
        const auto& n=net_.nodes[i];nodes[n.id]=static_cast<int>(i);
        require(n.kind==NodeKind::Junction||n.kind==NodeKind::Reservoir,"legacy node pump/valve boundaries are unsupported; use separate device edges");
        Impl::Head h;h.node=static_cast<int>(i);h.elevation=n.elevation;h.prescribed=n.reservoir_head;
        h.variable=n.kind==NodeKind::Reservoir?-1:0;p_->heads.push_back(h);
        initial_heads.push_back(n.kind==NodeKind::Reservoir?n.reservoir_head:n.initial_head);
    }
    auto assign_initial=[&](int h,double v) {
        require(!std::isfinite(initial_heads[h])||std::abs(initial_heads[h]-v)<1e-6,"inconsistent initial node heads");
        initial_heads[h]=v;
    };
    base_dt_=std::numeric_limits<double>::infinity();
    for(auto& pipe:net_.pipes) {
        if(pipe.wave_speed==-1) pipe.wave_speed=std::sqrt(o.bulk_modulus/o.density/(1+o.bulk_modulus*pipe.diameter*(1-o.poisson*o.poisson)/(o.young_modulus*pipe.thickness)));
        const int N=pipe.reaches>0?pipe.reaches:o.reaches;require(N>0,"invalid reach count");
        const int hs=nodes.at(pipe.start_node),ht=nodes.at(pipe.end_node);
        assign_initial(hs,pipe.initial_head_start);assign_initial(ht,pipe.initial_head_end);
        PipeState s;s.id=pipe.id;s.area=pipe.area();s.speed=pipe.wave_speed;s.dx=pipe.length/N;s.B=s.speed/(o.gravity*s.area);
        if(pipe.friction_flag>=0) s.fixed_f=pipe.friction_flag;
        else {
            require(pipe.friction_flag==-1,"only nonnegative fixed factor or -1 inference is supported");
            require(pipe.initial_flow!=0,"cannot infer friction at zero initial flow");
            const double u=pipe.initial_flow/s.area;
            s.fixed_f=(pipe.initial_head_start-pipe.initial_head_end)*2*o.gravity*pipe.diameter/(pipe.length*u*std::abs(u));
            require(s.fixed_f>=-1e-12&&std::isfinite(s.fixed_f),"invalid inferred Darcy factor");s.fixed_f=std::max(0.,s.fixed_f);
        }
        s.h.resize(N+1);s.z.resize(N+1);s.q_left.assign(N+1,pipe.initial_flow);s.q_right=s.q_left;
        s.cavity.assign(N+1,0);s.cavity_rate.assign(N+1,0);s.previous_velocity.assign(N+1,pipe.initial_flow/s.area);s.velocity_changes.resize(N+1);
        std::vector<int> hh(N+1),cc(N);hh.front()=hs;hh.back()=ht;
        for(int i=0;i<=N;++i) {
            const double t=double(i)/N;s.h[i]=pipe.initial_head_start+t*(pipe.initial_head_end-pipe.initial_head_start);
            s.z[i]=net_.nodes[hs].elevation+t*(net_.nodes[ht].elevation-net_.nodes[hs].elevation);
            if(i>0&&i<N) {hh[i]=static_cast<int>(p_->heads.size());Impl::Head h;h.variable=0;h.elevation=s.z[i];p_->heads.push_back(h);initial_heads.push_back(s.h[i]);}
        }
        const double capacity=o.gravity*s.area*s.dx/(s.speed*s.speed);
        for(int i=0;i<N;++i) {
            Impl::Cell cell;cell.left=hh[i];cell.right=hh[i+1];cell.capacity=capacity;
            cell.beta_dx=o.gravity*s.area/s.dx;cell.gamma=s.fixed_f/(2*pipe.diameter*s.area);
            cc[i]=static_cast<int>(p_->cells.size());p_->cells.push_back(cell);
            p_->heads[hh[i]].capacity+=.5*capacity;p_->heads[hh[i+1]].capacity+=.5*capacity;
        }
        p_->pipe_heads.push_back(std::move(hh));p_->pipe_cells.push_back(std::move(cc));states_.push_back(std::move(s));
        base_dt_=std::min(base_dt_,states_.back().dx/states_.back().speed);
    }
    if(o.dt>0) base_dt_=o.dt;
    std::vector<double> values,masses,scales;
    for(std::size_t h=0;h<p_->heads.size();++h) {
        require(std::isfinite(initial_heads[h]),"head of device-only node is missing");
        auto& item=p_->heads[h];item.scale=std::max(1.,std::abs(initial_heads[h]));
        if(item.variable>=0) {
            item.variable=static_cast<int>(values.size());values.push_back(initial_heads[h]);masses.push_back(item.capacity);
            scales.push_back(item.capacity>0?item.scale:1e-3);
        }
    }
    for(std::size_t k=0;k<net_.pipes.size();++k) for(int index:p_->pipe_cells[k]) {
        auto& cell=p_->cells[index];cell.variable=static_cast<int>(values.size());values.push_back(net_.pipes[k].initial_flow);masses.push_back(1);
        scales.push_back(std::max(1e-4,std::abs(net_.pipes[k].initial_flow)));
    }
    auto device=[&](int up,int down,int index,bool pump,double flow) {
        Impl::Edge e;e.up=nodes.at(up);e.down=nodes.at(down);e.index=index;e.pump=pump;e.variable=static_cast<int>(values.size());
        e.hscale=std::max(1.,std::abs(initial_heads[e.up]-initial_heads[e.down]));e.qscale=std::max(1e-4,std::abs(flow));
        values.push_back(flow);masses.push_back(0);scales.push_back(1);p_->edges.push_back(e);
    };
    for(std::size_t i=0;i<net_.constant_speed_pumps.size();++i) {
        const auto& p=net_.constant_speed_pumps[i];
        require(p.head_a2<=0&&(p.head_a1<0||p.head_a2<0),"pump curve must permit a locally decreasing forward branch");
        if(p.initial_flow>0) require(p.head_a1+2*p.head_a2*p.initial_flow<0,
            "initial pump flow must lie on the locally decreasing forward branch");
        device(p.upstream_node,p.downstream_node,static_cast<int>(i),true,p.initial_flow);
    }
    for(std::size_t i=0;i<net_.resistance_valves.size();++i) {
        const auto& v=net_.resistance_valves[i];
        require(v.resistance>0,"zero-resistance valve introduces an unsupported index-changing ideal head constraint");
        device(v.upstream_node,v.downstream_node,static_cast<int>(i),false,v.initial_flow);
    }
    const int nu=static_cast<int>(values.size());p_->value=Eigen::Map<Vector>(values.data(),nu);p_->mass=Eigen::Map<Vector>(masses.data(),nu);p_->scale=Eigen::Map<Vector>(scales.data(),nu);
    for(int i=0;i<nu;++i) if(p_->mass[i]==0) p_->algebraic.push_back(i);
    Vector f;std::vector<double> flux;p_->evaluate(net_,p_->value,0,f,nullptr,&flux);p_->check_branch(net_,p_->value,0);
    for(const auto& e:p_->edges) require(std::abs(f[e.variable])<=1e-7,"initial device law disagrees with supplied snapshot");
    for(const auto& h:p_->heads) if(h.variable>=0&&h.capacity==0)
        require(std::abs(f[h.variable])<=o.initial_continuity_tolerance+1e-8,"initial device-only node continuity is inconsistent");
    for(std::size_t h=0;h<net_.nodes.size();++h) {
        const auto& n=net_.nodes[h];
        if(n.pressure_dependent_demand)
            require(std::abs(n.demand_at(0,initial_heads[h])-n.demand)<=1e-11+1e-7*std::max(1e-6,std::abs(n.demand)),"PDD law does not match initial withdrawal");
    }
    node_heads_.assign(initial_heads.begin(),initial_heads.begin()+net_.nodes.size());
    for(std::size_t k=0;k<net_.pipes.size();++k) cell_flows_.emplace_back(p_->pipe_cells[k].size(),net_.pipes[k].initial_flow);
    for(const auto& edge:p_->edges) {
        Gl2DeviceState s;s.upstream_head=initial_heads[edge.up];s.downstream_head=initial_heads[edge.down];s.flow=p_->value[edge.variable];
        if(edge.pump) {s.id=net_.constant_speed_pumps[edge.index].id;s.non_return_closed=net_.constant_speed_pumps[edge.index].non_return&&s.flow==0;pumps_.push_back(s);}
        else {s.id=net_.resistance_valves[edge.index].id;s.conductance=net_.resistance_valves[edge.index].conductance_at(0);valves_.push_back(s);}
    }
    for(double h:initial_heads) {diag_.min_head=std::min(diag_.min_head,h);diag_.max_head=std::max(diag_.max_head,h);}
    gl2_diag_.stage_unknowns=nu*p_->stages;
    net_.warnings.push_back("GL2/FV uses conservative staggered second-order space with cell flows and trapezoidal head storage. Its source and spatial operators differ from original PRC; ImplicitMidpoint is the same-space temporal control. Order four applies only to smooth Gauss-Legendre time integration on a regular algebraic branch.");
}
Gl2Solver::~Gl2Solver()=default;

void Gl2Solver::step(double dt) {
    require(std::isfinite(dt)&&dt>0&&std::isfinite(diag_.time+dt)&&diag_.time+dt>diag_.time,"invalid time step");
    const int nu=static_cast<int>(p_->value.size()),ns=p_->stages;
    const double time=diag_.time;
    Vector stage(nu*ns);for(int s=0;s<ns;++s) stage.segment(s*nu,nu)=p_->value;
    double max_linear=0,stage_norm=0;int iterations=0;
    auto stage_system=[&](const Vector& x,Vector& residual,Sparse* jac) {
        residual.setZero(nu*ns);std::vector<Triplet> entries;
        std::array<Vector,2> rhs;std::array<std::vector<Triplet>,2> deriv;
        for(int r=0;r<ns;++r) p_->evaluate(net_,x.segment(r*nu,nu),time+p_->c[r]*dt,rhs[r],jac?&deriv[r]:nullptr);
        for(int s=0;s<ns;++s) {
            for(int i=0;i<nu;++i) {
                const int row=s*nu+i;
                if(p_->mass[i]>0) {
                    residual[row]=(x[row]-p_->value[i])/p_->scale[i];
                    for(int r=0;r<ns;++r) residual[row]-=dt*p_->a[s*ns+r]*rhs[r][i]/(p_->mass[i]*p_->scale[i]);
                    if(jac) entries.emplace_back(row,row,1/p_->scale[i]);
                } else residual[row]=rhs[s][i]/p_->scale[i];
            }
            if(jac) for(int r=0;r<ns;++r) for(const auto& entry:deriv[r]) {
                const int i=entry.row();
                if(p_->mass[i]>0) entries.emplace_back(s*nu+i,r*nu+entry.col(),-dt*p_->a[s*ns+r]*entry.value()/(p_->mass[i]*p_->scale[i]));
                else if(r==s) entries.emplace_back(s*nu+i,r*nu+entry.col(),entry.value()/p_->scale[i]);
            }
        }
        if(jac) {jac->resize(nu*ns,nu*ns);jac->setFromTriplets(entries.begin(),entries.end());jac->makeCompressed();}
    };
    bool solved=false;
    for(int iter=0;iter<max_iterations;++iter) {
        Vector residual;Sparse jac;stage_system(stage,residual,&jac);stage_norm=residual.lpNorm<Eigen::Infinity>();
        require(std::isfinite(stage_norm),"non-finite stage residual");
        if(stage_norm<=newton_tolerance) {solved=true;iterations=iter;break;}
        // Cache symbolic analysis only after comparing the exact compressed
        // pattern: active pump/closed-valve branches may change its structure.
        std::vector<int> outer(jac.outerIndexPtr(),jac.outerIndexPtr()+jac.outerSize()+1);
        std::vector<int> inner(jac.innerIndexPtr(),jac.innerIndexPtr()+jac.nonZeros());
        if(!p_->analyzed||outer!=p_->previous_outer||inner!=p_->previous_inner) {
            p_->stage_lu.analyzePattern(jac);p_->previous_outer=std::move(outer);p_->previous_inner=std::move(inner);p_->analyzed=true;
        }
        p_->stage_lu.factorize(jac);
        require(p_->stage_lu.info()==Eigen::Success,"stage Jacobian factorization failed (possibly singular algebraic device topology)");
        Vector change=p_->stage_lu.solve(-residual);
        require(p_->stage_lu.info()==Eigen::Success&&change.allFinite(),"stage linear solve failed");
        const double linear=(jac*change+residual).lpNorm<Eigen::Infinity>();max_linear=std::max(max_linear,linear);
        require(linear<=1e-9*(1+stage_norm),"stage linear residual exceeds tolerance");
        bool accepted=false;
        for(double alpha=1;alpha>=1./4096;alpha*=.5) {
            Vector trial=stage+alpha*change,rr;stage_system(trial,rr,nullptr);
            const double norm=rr.lpNorm<Eigen::Infinity>();
            if(std::isfinite(norm)&&(norm<stage_norm*(1-1e-4*alpha)||norm<=newton_tolerance)) {stage=std::move(trial);accepted=true;break;}
        }
        require(accepted,"stage Newton line search failed; state and time unchanged");
    }
    require(solved,"stage Newton did not converge; state and time unchanged");
    std::array<Vector,2> rhs;std::array<std::vector<double>,2> stage_flux;
    Vector next=p_->value;double external=0;
    for(int s=0;s<ns;++s) {
        const Vector xs=stage.segment(s*nu,nu);p_->check_branch(net_,xs,time+p_->c[s]*dt);
        p_->evaluate(net_,xs,time+p_->c[s]*dt,rhs[s],nullptr,&stage_flux[s]);
        for(int i=0;i<nu;++i) if(p_->mass[i]>0) next[i]+=dt*p_->b[s]*rhs[s][i]/p_->mass[i];
        // Cell/device contributions cancel in this sum. Reservoir flux is the
        // supply necessary to keep its half-cell pressure storage constant.
        double rate=0;
        for(std::size_t h=0;h<p_->heads.size();++h) if(p_->heads[h].variable>=0) rate+=stage_flux[s][h];
        external+=dt*p_->b[s]*rate;
    }
    // Gauss methods are not stiffly accurate: algebraic endpoint unknowns
    // must be solved at t+dt, after differential endpoint reconstruction.
    for(int i:p_->algebraic) next[i]=stage[(ns-1)*nu+i];
    const int na=static_cast<int>(p_->algebraic.size());std::vector<int> local(nu,-1);
    for(int k=0;k<na;++k) local[p_->algebraic[k]]=k;
    double endpoint_norm=0;int endpoint_iterations=0;
    if(na) {
        bool endpoint_solved=false;
        for(int iter=0;iter<max_iterations;++iter) {
            Vector f;std::vector<Triplet> jj;p_->evaluate(net_,next,time+dt,f,&jj);
            Vector r(na);for(int k=0;k<na;++k) r[k]=f[p_->algebraic[k]]/p_->scale[p_->algebraic[k]];
            endpoint_norm=r.lpNorm<Eigen::Infinity>();
            require(std::isfinite(endpoint_norm),"non-finite endpoint algebraic residual");
            if(endpoint_norm<=newton_tolerance) {endpoint_solved=true;endpoint_iterations=iter;break;}
            std::vector<Triplet> entries;
            for(const auto& e:jj) if(local[e.row()]>=0&&local[e.col()]>=0) entries.emplace_back(local[e.row()],local[e.col()],e.value()/p_->scale[e.row()]);
            Sparse j(na,na);j.setFromTriplets(entries.begin(),entries.end());Eigen::SparseLU<Sparse> lu;lu.compute(j);
            require(lu.info()==Eigen::Success,"endpoint algebraic Jacobian singular; no arbitrary regularization applied");
            Vector change=lu.solve(-r);require(lu.info()==Eigen::Success&&change.allFinite(),"endpoint algebraic solve failed");
            const double linear=(j*change+r).lpNorm<Eigen::Infinity>();max_linear=std::max(max_linear,linear);
            require(linear<=1e-9*(1+endpoint_norm),"endpoint linear residual exceeds tolerance");
            bool accepted=false;
            for(double alpha=1;alpha>=1./4096;alpha*=.5) {
                Vector trial=next;for(int k=0;k<na;++k) trial[p_->algebraic[k]]+=alpha*change[k];
                Vector ff;p_->evaluate(net_,trial,time+dt,ff);double norm=0;
                for(int i:p_->algebraic) norm=std::max(norm,std::abs(ff[i]/p_->scale[i]));
                if(std::isfinite(norm)&&(norm<endpoint_norm*(1-1e-4*alpha)||norm<=newton_tolerance)) {next=std::move(trial);accepted=true;break;}
            }
            require(accepted,"endpoint algebraic line search failed; state unchanged");
        }
        require(endpoint_solved,"endpoint algebraic solve did not converge; state unchanged");
    }
    p_->check_branch(net_,next,time+dt);
    Vector endpoint_rhs;std::vector<double> flux;p_->evaluate(net_,next,time+dt,endpoint_rhs,nullptr,&flux);
    auto new_states=states_;auto new_nodes=node_heads_;auto new_pumps=pumps_;auto new_valves=valves_;
    double storage=0,min_head=std::numeric_limits<double>::infinity(),max_head=-min_head,max_cfl=0,max_junction=0;
    std::vector<double> hdot(p_->heads.size());
    for(std::size_t h=0;h<p_->heads.size();++h) {
        const auto& head=p_->heads[h]; const double H=p_->head(next,static_cast<int>(h));
        min_head=std::min(min_head,H);max_head=std::max(max_head,H);
        if(h<net_.nodes.size()) new_nodes[h]=H;
        if(head.variable>=0&&head.capacity>0) {
            storage+=head.capacity*(next[head.variable]-p_->value[head.variable]);hdot[h]=flux[h]/head.capacity;
        }
    }
    std::vector<double> reconstructed_balance(net_.nodes.size());
    for(std::size_t h=0;h<net_.nodes.size();++h) reconstructed_balance[h]=net_.nodes[h].demand_at(time+dt,new_nodes[h]);
    for(std::size_t k=0;k<new_states.size();++k) {
        auto& state=new_states[k];const auto& hh=p_->pipe_heads[k];const auto& cc=p_->pipe_cells[k];const int N=static_cast<int>(cc.size());
        for(int i=0;i<=N;++i) state.h[i]=p_->head(next,hh[i]);
        for(int i=1;i<N;++i) state.q_left[i]=state.q_right[i]=.5*(next[p_->cells[cc[i-1]].variable]+next[p_->cells[cc[i]].variable]);
        const auto& left=p_->cells[cc.front()];const auto& right=p_->cells[cc.back()];
        state.q_left.front()=state.q_right.front()=next[left.variable]+.5*left.capacity*hdot[hh.front()];
        state.q_left.back()=state.q_right.back()=next[right.variable]-.5*right.capacity*hdot[hh.back()];
        reconstructed_balance[hh.front()]+=state.q_right.front();reconstructed_balance[hh.back()]-=state.q_left.back();
        for(int i=0;i<=N;++i) state.previous_velocity[i]=state.q_right[i]/state.area;
        max_cfl=std::max(max_cfl,state.speed*dt/state.dx);
    }
    for(const auto& edge:p_->edges) {
        auto& s=edge.pump?new_pumps[edge.index]:new_valves[edge.index];s.upstream_head=p_->head(next,edge.up);s.downstream_head=p_->head(next,edge.down);s.flow=next[edge.variable];
        reconstructed_balance[edge.up]+=s.flow;reconstructed_balance[edge.down]-=s.flow;
        if(edge.pump) s.non_return_closed=net_.constant_speed_pumps[edge.index].non_return&&s.flow<=1e-11+1e-9*edge.qscale;
        else s.conductance=net_.resistance_valves[edge.index].conductance_at(time+dt);
    }
    for(std::size_t h=0;h<net_.nodes.size();++h) if(net_.nodes[h].kind!=NodeKind::Reservoir)
        max_junction=std::max(max_junction,std::abs(reconstructed_balance[h]));
    require(max_junction<=1e-10,"reconstructed ideal-junction continuity residual exceeds tolerance");
    const double balance=storage-external;
    require(std::abs(balance)<=1e-9*(1+std::abs(storage)+std::abs(external)),"physical volume balance failed");
    // Commit only after every stage, endpoint, branch, and balance check passes.
    for(std::size_t k=0;k<cell_flows_.size();++k) for(std::size_t j=0;j<cell_flows_[k].size();++j)
        cell_flows_[k][j]=next[p_->cells[p_->pipe_cells[k][j]].variable];
    p_->value=std::move(next);states_=std::move(new_states);node_heads_=std::move(new_nodes);pumps_=std::move(new_pumps);valves_=std::move(new_valves);
    diag_.time=time+dt;diag_.dt=dt;diag_.max_cfl=max_cfl;diag_.max_junction_residual=max_junction;diag_.min_head=min_head;diag_.max_head=max_head;++diag_.steps;
    gl2_diag_.max_stage_scaled_residual=stage_norm;gl2_diag_.max_endpoint_scaled_residual=endpoint_norm;gl2_diag_.max_linear_scaled_residual=max_linear;
    gl2_diag_.physical_storage_change=storage;gl2_diag_.integrated_external_inflow=external;gl2_diag_.physical_storage_residual=balance;gl2_diag_.cumulative_storage_residual+=balance;
    gl2_diag_.last_newton_iterations=iterations;gl2_diag_.endpoint_newton_iterations=endpoint_iterations;
}
void Gl2Solver::run(const Observer& observer) {
    if(observer) observer(diag_.time,states_,diag_);
    while(diag_.time<net_.options.duration) {
        const double remaining=net_.options.duration-diag_.time;if(remaining<=1e-13*std::max(1.,net_.options.duration)) break;
        step(std::min(base_dt_,remaining));
        if(observer&&(diag_.steps%static_cast<std::size_t>(net_.options.output_every)==0||diag_.time>=net_.options.duration)) observer(diag_.time,states_,diag_);
    }
}
}
