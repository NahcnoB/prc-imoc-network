#include "v50/steady.hpp"
#include "v50/physics.hpp"
#include <Eigen/SparseLU>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_map>

namespace v50 {
namespace {
void require(bool condition,const std::string& message) {
    if(!condition) throw std::runtime_error("Steady initialization: "+message);
}
struct Vertex {
    double head=0,demand=0,elevation=0;
    bool fixed=false;
    int unknown=-1;
};
struct Edge {
    int from=0,to=0,pipe=-1;
    double q=0,resistance=0,fixed_f=-1;
};
Friction mode(const Network& n,const Pipe& p) {
    if(n.options.friction!=Friction::Legacy) return n.options.friction;
    if(p.friction_flag>=0 || p.friction_flag==-1) return Friction::Fixed;
    if(p.friction_flag==-2) return Friction::QuasiSteady;
    if(p.friction_flag==-3) return Friction::Brunone;
    throw std::runtime_error("Steady initialization: invalid legacy friction selector");
}
double loss(const Network& n,const Edge& e,double q) {
    if(e.pipe<0) return e.resistance*q*std::abs(q);
    const auto& p=n.pipes[e.pipe];
    if(e.fixed_f>=0) return e.fixed_f*p.length*q*std::abs(q)/(2*n.options.gravity*p.diameter*p.area()*p.area());
    const double re=std::abs(q)*p.diameter/(p.area()*n.options.viscosity);
    // This analytic laminar limit is finite at q=0, unlike f=64/Re alone.
    if(re<=2300) return 32*n.options.viscosity*p.length*q/(n.options.gravity*p.diameter*p.diameter*p.area());
    const double f=darcy_factor(re,p.roughness/p.diameter);
    return f*p.length*q*std::abs(q)/(2*n.options.gravity*p.diameter*p.area()*p.area());
}
double slope(const Network& n,const Edge& e,double q,double qscale) {
    if(e.pipe<0) return 2*e.resistance*std::abs(q);
    const auto& p=n.pipes[e.pipe];
    if(e.fixed_f>=0) return e.fixed_f*p.length*std::abs(q)/(n.options.gravity*p.diameter*p.area()*p.area());
    const double dq=std::max(qscale*1e-7,std::abs(q)*1e-6);
    return (loss(n,e,q+dq)-loss(n,e,q-dq))/(2*dq);
}
}

Network steady_initialize(Network n,SteadyReport* report) {
    require(!n.nodes.empty()&&!n.pipes.empty(),"empty network");
    require(n.turbines.empty(),"steady turbine initialization is not implemented; preserve the supplied EPANET operating point");
    require(n.constant_speed_pumps.empty()&&n.resistance_valves.empty(),"research device edges require the EPANET initial snapshot; steady reinitialization is unsupported");
    require(n.leaks.empty(),"pipe-interior leaks require different flows on their two sides; the legacy initial-flow record cannot represent this steady state");
    require(std::isfinite(n.options.gravity)&&n.options.gravity>0 &&
            std::isfinite(n.options.viscosity)&&n.options.viscosity>0,"invalid gravity or kinematic viscosity");
    std::unordered_map<int,int> nodes,pipes;
    std::vector<std::vector<int>> incoming(n.nodes.size()),outgoing(n.nodes.size());
    std::vector<Vertex> vertices;
    std::vector<int> common(n.nodes.size(),-1),up(n.nodes.size(),-1),down(n.nodes.size(),-1);
    for(std::size_t i=0;i<n.nodes.size();++i) {
        const auto& node=n.nodes[i];
        require(!node.pressure_dependent_demand,"pressure-dependent demand steady initialization is unsupported; preserve the EPANET snapshot");
        require(nodes.emplace(node.id,int(i)).second,"duplicate node ID");
        require(std::isfinite(node.demand)&&std::isfinite(node.elevation),"non-finite node data");
        require(node.kind!=NodeKind::Pump,"pump operating-point branch selection is not implemented; preserve supplied initial conditions for pump cases");
        if(node.kind==NodeKind::Valve) {
            require(node.demand==0,"demand on a valve node is unsupported");
            up[i]=int(vertices.size()); vertices.push_back({0,0,node.elevation,false,-1});
            down[i]=int(vertices.size()); vertices.push_back({0,0,node.elevation,false,-1});
        } else {
            require(node.kind==NodeKind::Reservoir||node.kind==NodeKind::Junction,"unsupported node kind");
            const bool fixed=node.kind==NodeKind::Reservoir;
            require(!fixed||std::isfinite(node.reservoir_head),"non-finite reservoir head");
            common[i]=int(vertices.size());
            vertices.push_back({fixed?node.reservoir_head:0,node.demand,node.elevation,fixed,-1});
        }
    }
    std::vector<Edge> edges;
    std::vector<int> pipe_edge(n.pipes.size());
    std::vector<int> open_valve_edge;
    std::vector<double> initial_head_sum(vertices.size(),0);
    std::vector<int> initial_head_count(vertices.size(),0);
    double qscale=1e-6;
    for(const auto& node:n.nodes) qscale=std::max(qscale,std::abs(node.demand));
    for(std::size_t k=0;k<n.pipes.size();++k) {
        const auto& p=n.pipes[k];
        require(pipes.emplace(p.id,int(k)).second,"duplicate pipe ID");
        require(nodes.count(p.start_node)&&nodes.count(p.end_node),"pipe references an unknown node");
        require(p.start_node!=p.end_node,"self-loop pipe is unsupported");
        require(std::isfinite(p.length)&&p.length>0&&std::isfinite(p.diameter)&&p.diameter>0&&
                std::isfinite(p.roughness)&&p.roughness>=0&&p.roughness<p.diameter,"invalid pipe geometry");
        require(std::isfinite(p.initial_flow)&&std::isfinite(p.initial_head_start)&&std::isfinite(p.initial_head_end),"non-finite initial pipe data");
        const int a=nodes.at(p.start_node),b=nodes.at(p.end_node);
        outgoing[a].push_back(int(k)); incoming[b].push_back(int(k));
        Edge e;
        e.from=common[a]>=0?common[a]:down[a];
        e.to=common[b]>=0?common[b]:up[b];
        e.pipe=int(k);e.q=p.initial_flow;
        if(mode(n,p)==Friction::Fixed) {
            if(p.friction_flag>=0) e.fixed_f=p.friction_flag;
            else {
                require(p.initial_flow!=0,"fixed friction cannot be inferred from zero initial flow; supply a positive friction factor or use quasi-steady friction");
                e.fixed_f=(p.initial_head_start-p.initial_head_end)*2*n.options.gravity*p.diameter*p.area()*p.area()/
                    (p.length*p.initial_flow*std::abs(p.initial_flow));
            }
            require(std::isfinite(e.fixed_f)&&e.fixed_f>0,"steady initialization needs a positive fixed friction factor");
        }
        pipe_edge[k]=int(edges.size());edges.push_back(e);
        initial_head_sum[e.from]+=p.initial_head_start;++initial_head_count[e.from];
        initial_head_sum[e.to]+=p.initial_head_end;++initial_head_count[e.to];
        qscale=std::max(qscale,std::abs(e.q));
    }
    for(std::size_t i=0;i<n.nodes.size();++i) if(n.nodes[i].kind==NodeKind::Valve) {
        auto& node=n.nodes[i];
        require(incoming[i].size()==1&&outgoing[i].size()<=1,"valve must have one upstream pipe and at most one downstream pipe");
        const auto& pu=n.pipes[incoming[i][0]];
        const double hd=outgoing[i].empty()?node.valve.outlet_head:n.pipes[outgoing[i][0]].initial_head_start;
        if(outgoing[i].empty()) {
            require(std::isfinite(hd),"non-finite terminal valve outlet head");
            vertices[down[i]].fixed=true;vertices[down[i]].head=hd;
        }
        const double opening=valve_opening(node.valve,0);
        require(opening==0||opening==1,"partially open initial valves need an explicit resistance record, unavailable in the legacy format");
        if(opening==0) continue;
        require(pu.initial_flow!=0,"open-valve resistance cannot be inferred from zero initial flow");
        const double r=(pu.initial_head_end-hd)/(pu.initial_flow*std::abs(pu.initial_flow));
        require(std::isfinite(r)&&r>0,"open valve needs a positive identifiable initial resistance");
        open_valve_edge.push_back(int(edges.size()));
        edges.push_back({up[i],down[i],-1,pu.initial_flow,r,-1});
    }
    for(std::size_t i=0;i<vertices.size();++i)
        if(!vertices[i].fixed&&initial_head_count[i]) vertices[i].head=initial_head_sum[i]/initial_head_count[i];
    // Each hydraulic component needs an absolute head reference. Closed valves
    // deliberately disconnect the graph; external fixed outlets may stand alone.
    std::vector<std::vector<int>> neighbors(vertices.size());
    for(const auto& e:edges) {neighbors[e.from].push_back(e.to);neighbors[e.to].push_back(e.from);}
    std::vector<bool> seen(vertices.size(),false);
    for(std::size_t start=0;start<vertices.size();++start) if(!seen[start]) {
        bool anchored=false;
        std::vector<int> todo{int(start)};seen[start]=true;
        for(std::size_t i=0;i<todo.size();++i) {
            const int v=todo[i];anchored=anchored||vertices[v].fixed;
            for(int w:neighbors[v]) if(!seen[w]) {seen[w]=true;todo.push_back(w);}
        }
        require(anchored,"a hydraulic component has no fixed-head reservoir or terminal outlet");
    }
    int nh=0;
    double href=0,hscale=1;
    for(auto& v:vertices) if(v.fixed) {href=v.head;break;}
    for(auto& v:vertices) {
        if(v.fixed) hscale=std::max(hscale,std::abs(v.head-href));
        else v.unknown=nh++;
    }
    for(const auto& e:edges) hscale=std::max(hscale,std::abs(loss(n,e,qscale)));
    require(std::isfinite(hscale),"non-finite hydraulic scale");
    const int count=nh+int(edges.size());
    Eigen::VectorXd x(count);
    for(const auto& v:vertices) if(!v.fixed) x[v.unknown]=(v.head-href)/hscale;
    for(std::size_t k=0;k<edges.size();++k) x[nh+int(k)]=edges[k].q/qscale;
    SteadyReport result;
    result.mass_tolerance=1e-10+1e-9*qscale;
    result.head_tolerance=1e-8+1e-10*hscale;
    auto head=[&](int v,const Eigen::VectorXd& values) {
        return vertices[v].fixed?vertices[v].head:href+hscale*values[vertices[v].unknown];
    };
    auto residual=[&](const Eigen::VectorXd& values) {
        Eigen::VectorXd r=Eigen::VectorXd::Zero(count);
        for(const auto& v:vertices) if(!v.fixed) r[v.unknown]=v.demand/qscale;
        for(std::size_t k=0;k<edges.size();++k) {
            const auto& e=edges[k];const double q=values[nh+int(k)]*qscale;
            if(!vertices[e.from].fixed) r[vertices[e.from].unknown]+=q/qscale;
            if(!vertices[e.to].fixed) r[vertices[e.to].unknown]-=q/qscale;
            r[nh+int(k)]=(head(e.from,values)-head(e.to,values)-loss(n,e,q))/hscale;
        }
        return r;
    };
    auto converged=[&](const Eigen::VectorXd& r) {
        result.max_mass_residual=nh?r.head(nh).cwiseAbs().maxCoeff()*qscale:0;
        result.max_head_residual=r.tail(edges.size()).cwiseAbs().maxCoeff()*hscale;
        return result.max_mass_residual<=result.mass_tolerance&&result.max_head_residual<=result.head_tolerance;
    };
    bool success=false;
    for(int iteration=0;iteration<=100;++iteration) {
        const Eigen::VectorXd r=residual(x);
        require(r.allFinite(),"non-finite equation residual");
        result.iterations=iteration;
        if(converged(r)) {success=true;break;}
        if(iteration==100) break;
        std::vector<Eigen::Triplet<double>> entries;
        for(std::size_t k=0;k<edges.size();++k) {
            const auto& e=edges[k];const int row=nh+int(k);
            if(!vertices[e.from].fixed) {
                entries.emplace_back(vertices[e.from].unknown,row,1);
                entries.emplace_back(row,vertices[e.from].unknown,1);
            }
            if(!vertices[e.to].fixed) {
                entries.emplace_back(vertices[e.to].unknown,row,-1);
                entries.emplace_back(row,vertices[e.to].unknown,-1);
            }
            const double derivative=slope(n,e,x[row]*qscale,qscale)*qscale/hscale;
            require(std::isfinite(derivative)&&derivative>=0,"invalid headloss derivative");
            // A positive Jacobian floor permits Newton steps at rest. It changes
            // only the search direction; acceptance uses the unmodified law.
            entries.emplace_back(row,row,-std::max(derivative,1e-8));
        }
        Eigen::SparseMatrix<double> jacobian(count,count);
        jacobian.setFromTriplets(entries.begin(),entries.end());
        Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
        solver.compute(jacobian);
        require(solver.info()==Eigen::Success,"singular hydraulic Jacobian");
        const Eigen::VectorXd change=solver.solve(-r);
        require(solver.info()==Eigen::Success&&change.allFinite(),"linear solve failed");
        require((jacobian*change+r).norm()<=1e-8*(1+r.norm()),"linear solve residual exceeds tolerance");
        bool accepted=false;
        double step=1;
        for(int backtrack=0;backtrack<60;++backtrack,step*=.5) {
            Eigen::VectorXd trial=x+step*change;
            const Eigen::VectorXd rt=residual(trial);
            if(rt.allFinite()&&rt.squaredNorm()<=(1-1e-4*step)*r.squaredNorm()) {
                x=std::move(trial);accepted=true;break;
            }
        }
        require(accepted,"Newton line search failed");
    }
    require(success,"mass/head residuals did not converge in 100 iterations");
    // Independently reevaluate physical equations, not pressure changes or the
    // linearized solver's residual, before returning an initial condition.
    std::vector<double> balance(vertices.size());
    for(std::size_t i=0;i<vertices.size();++i) balance[i]=vertices[i].demand;
    result.max_head_residual=0;
    for(std::size_t k=0;k<edges.size();++k) {
        const auto& e=edges[k];const double q=x[nh+int(k)]*qscale;
        balance[e.from]+=q;balance[e.to]-=q;
        result.max_head_residual=std::max(result.max_head_residual,std::abs(head(e.from,x)-head(e.to,x)-loss(n,e,q)));
    }
    result.max_mass_residual=0;
    for(std::size_t i=0;i<vertices.size();++i) if(!vertices[i].fixed)
        result.max_mass_residual=std::max(result.max_mass_residual,std::abs(balance[i]));
    require(result.max_mass_residual<=result.mass_tolerance&&result.max_head_residual<=result.head_tolerance,"final independent conservation check failed");
    for(int k:open_valve_edge)
        require(std::abs(loss(n,edges[k],x[nh+k]*qscale))>10*result.head_tolerance,
                "computed open-valve headloss is too small to preserve its resistance accurately in the legacy initial-condition record");
    for(std::size_t k=0;k<n.pipes.size();++k) {
        auto& p=n.pipes[k];const auto& e=edges[pipe_edge[k]];
        p.initial_flow=x[nh+pipe_edge[k]]*qscale;
        p.initial_head_start=head(e.from,x);p.initial_head_end=head(e.to,x);
        require(p.initial_head_start>=vertices[e.from].elevation+n.options.vapor_head&&
                p.initial_head_end>=vertices[e.to].elevation+n.options.vapor_head,"computed liquid-only initial head is below vapor pressure");
        if(e.fixed_f>=0) p.friction_flag=e.fixed_f; // retain the inferred coefficient even at zero final flow
        if(mode(n,p)==Friction::Zielke)
            require(std::abs(p.initial_flow)*p.diameter/(p.area()*n.options.viscosity)<=2300,"Zielke initial state must remain laminar (Re <= 2300)");
    }
    for(std::size_t i=0;i<n.nodes.size();++i) {
        n.nodes[i].starts.clear();n.nodes[i].ends.clear();
        for(int k:outgoing[i]) n.nodes[i].starts.push_back(n.pipes[k].id);
        for(int k:incoming[i]) n.nodes[i].ends.push_back(n.pipes[k].id);
    }
    n.warnings.push_back("Initial pipe heads/flows recomputed using a water steady-state mass and Darcy headloss solve.");
    if(report) *report=result;
    return n;
}
}
