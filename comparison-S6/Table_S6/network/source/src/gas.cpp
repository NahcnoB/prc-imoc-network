#ifndef NET_PAT
#define NET_PAT 0
#endif
#ifndef NET_NEWT
#define NET_NEWT 0
#endif
#ifndef NET_WORK
#define NET_WORK 0
#endif
#ifndef NET_PATLOG
#define NET_PATLOG 0
#endif
#if NET_PATLOG
#include <cstdio>
#endif
#include "v50/gas.hpp"
#include <Eigen/SparseLU>
#include <Eigen/Dense>
#ifndef NET_DENSE
#define NET_DENSE 0
#endif
#ifndef NET_DENSE_MAX
#define NET_DENSE_MAX 32
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace v50::gas {
namespace {
constexpr double pi=3.1415926535897932384626433832795;
using Sparse=Eigen::SparseMatrix<double>;
using Triplet=Eigen::Triplet<double>;
void require(bool yes,const std::string& why) {if(!yes) throw std::runtime_error("gas PRC: "+why);}
void require(bool yes,const char* why) {if(!yes) throw std::runtime_error(std::string("gas PRC: ")+why);}
bool positive(double x) {return std::isfinite(x)&&x>0;}
void validate_series(const Series& s) {
    require(!s.times.empty()&&s.times.size()==s.values.size(),"boundary series must have equal nonempty time/value arrays");
    for(std::size_t i=0;i<s.times.size();++i) {
        require(std::isfinite(s.times[i])&&std::isfinite(s.values[i]),"boundary series contains a non-finite value");
        require(i==0||s.times[i]>s.times[i-1],"boundary series times must increase strictly");
    }
}
double interpolate_series(const Series& s,double t) {
    require(std::isfinite(t)&&t>=s.times.front()&&t<=s.times.back(),"boundary time is outside its supplied range");
    auto hi=std::lower_bound(s.times.begin(),s.times.end(),t);
    if(hi==s.times.begin()) return s.values.front();
    if(hi==s.times.end()) return s.values.back();
    const auto j=static_cast<std::size_t>(hi-s.times.begin());
    if(*hi==t) return s.values[j];
    const double w=(t-s.times[j-1])/(s.times[j]-s.times[j-1]);
    return (1-w)*s.values[j-1]+w*s.values[j];
}
std::vector<double> tridiagonal(double k,double ell,std::vector<double> rhs) {
    if(rhs.empty()) return rhs;
    std::vector<double> upper(rhs.size());
    double pivot=2*k;
    for(std::size_t i=0;i<rhs.size();++i) {
        if(i) {pivot=2*k+ell*upper[i-1];rhs[i]+=ell*rhs[i-1];}
        require(positive(pivot),"invalid interior pressure pivot");
        upper[i]=-ell/pivot;rhs[i]/=pivot;
    }
    for(std::size_t j=rhs.size()-1;j>0;--j) rhs[j-1]-=upper[j-1]*rhs[j];
    return rhs;
}
struct PrcBlock {
    double k=0,ell=0;
    std::vector<double> plus,minus,particular,left,right;
    std::array<double,4> matrix{};
    std::array<double,2> rhs{};
};
double total_mass(const std::vector<State>& states,double b2) {
    long double mass=0;
    for(const auto& s:states) {
        long double sum=.5L*(s.pressure.front()+s.pressure.back());
        for(std::size_t j=1;j+1<s.pressure.size();++j) sum+=s.pressure[j];
        mass+=s.area*s.dx/b2*sum;
    }
    return static_cast<double>(mass);
}
double mass_change(const std::vector<State>& old,const std::vector<State>& next,double b2) {
    // Difference before summation avoids subtracting two large inventory totals.
    long double change=0;
    for(std::size_t k=0;k<old.size();++k) {
        const auto& a=old[k];const auto& b=next[k];long double sum=0;
        for(std::size_t j=0;j<a.pressure.size();++j)
            sum+=(j==0||j+1==a.pressure.size()?.5L:1.L)*(static_cast<long double>(b.pressure[j])-a.pressure[j]);
        change+=a.area*a.dx/b2*sum;
    }
    return static_cast<double>(change);
}
}
double Series::at(double time) const {validate_series(*this);return interpolate_series(*this,time);}

struct Solver::Impl {
    double b2=0,base_dt=0;
    Eigen::SparseLU<Eigen::SparseMatrix<double>> lu;bool pattern=false;
    Sparse pat;long long analyses=0,factorizations=0;           // NET_PAT
    Eigen::MatrixXd dj;Eigen::PartialPivLU<Eigen::MatrixXd> dlu;   // NET_DENSE
    std::vector<Triplet> entries;std::vector<PrcBlock> blocks;std::vector<State> scratch;std::vector<double> tu; // NET_WORK
#if NET_PATLOG
    ~Impl(){std::fprintf(stderr,"PATLOG analyses %lld factorizations %lld\n",analyses,factorizations);}
#endif
    std::vector<std::array<int,2>> endpoints;
    std::vector<std::array<int,2>> compressor_endpoints;
    std::vector<double> pressure,source_coefficient;
};
Solver::Solver(Network n):net_(std::move(n)),impl_(std::make_unique<Impl>()) {
    const auto& o=net_.options;
    require(std::isfinite(o.dt)&&o.dt>=0,"dt must be finite and nonnegative (zero selects the minimum acoustic cell travel time)");
    require(std::isfinite(o.duration)&&o.duration>=0,"duration must be finite and nonnegative");
    require(positive(o.temperature)&&positive(o.molar_mass)&&positive(o.gas_constant),"temperature, molar mass and gas constant must be finite and positive");
    require(positive(o.max_mach)&&o.max_mach<=1,"max_mach must be in (0,1]");
    require(o.reaches>0&&o.max_iterations>0&&o.max_iterations<=1000,"reaches and bounded iteration count must be positive");
    require(positive(o.absolute_tolerance)&&std::isfinite(o.relative_tolerance)&&o.relative_tolerance>=0,"invalid nonlinear residual tolerances");
    require(!net_.nodes.empty()&&!net_.pipes.empty(),"network needs nodes and pipes");
    impl_->b2=o.gas_constant*o.temperature/o.molar_mass;
    require(positive(impl_->b2),"invalid ideal-isothermal wave speed");
    const double speed=std::sqrt(impl_->b2);
    std::unordered_map<std::string,int> ids,pipe_ids;
    std::vector<int> degree(net_.nodes.size());
    std::vector<double> balance(net_.nodes.size());
    for(std::size_t i=0;i<net_.nodes.size();++i) {
        const auto& a=net_.nodes[i];
        require(!a.id.empty()&&ids.emplace(a.id,int(i)).second,"node ids must be nonempty and unique");
        require(a.kind==Kind::Pressure||a.kind==Kind::Demand,"unsupported node kind");
        require(positive(a.initial_pressure),"initial absolute node pressure must be positive");
        validate_series(a.boundary);
        require(a.boundary.times.front()<=0&&a.boundary.times.back()>=o.duration,"each boundary series must cover [0,duration]");
        if(a.kind==Kind::Pressure) {
            for(double p:a.boundary.values) require(positive(p),"prescribed absolute pressure must be positive");
            require(std::abs(a.boundary.at(0)-a.initial_pressure)<=64*std::numeric_limits<double>::epsilon()*a.initial_pressure,"initial pressure disagrees with prescribed pressure at t=0");
        } else balance[i]=a.boundary.at(0);
        impl_->pressure.push_back(a.initial_pressure);
    }
    impl_->base_dt=std::numeric_limits<double>::infinity();
    double flow_scale=1;
    for(const auto& p:net_.pipes) {
        require(!p.id.empty()&&pipe_ids.emplace(p.id,int(pipe_ids.size())).second,"pipe ids must be nonempty and unique");
        require(ids.count(p.start)&&ids.count(p.end),"pipe refers to an unknown endpoint");
        require(positive(p.length)&&positive(p.diameter)&&std::isfinite(p.friction)&&p.friction>=0,"pipe length/diameter must be positive and Darcy friction nonnegative");
        require(std::isfinite(p.initial_mass_flow)&&p.reaches>=0,"invalid initial mass flow or reach count");
        const int cells=p.reaches>0?p.reaches:o.reaches;
        const int a=ids.at(p.start),b=ids.at(p.end);++degree[a];++degree[b];
        balance[a]+=p.initial_mass_flow;balance[b]-=p.initial_mass_flow;
        flow_scale=std::max(flow_scale,std::abs(p.initial_mass_flow));
        State s;s.id=p.id;s.area=pi*p.diameter*p.diameter/4;s.dx=p.length/cells;s.speed=speed;
        require(positive(s.area)&&positive(s.dx),"unresolved pipe geometry");
        s.pressure.resize(static_cast<std::size_t>(cells)+1);s.mass_flow.assign(s.pressure.size(),p.initial_mass_flow);
        require(p.initial_pressures.empty()||p.initial_pressures.size()==s.pressure.size(),"initial_pressures must contain exactly reaches+1 values");
        for(int j=0;j<=cells;++j) {
            const double w=static_cast<double>(j)/cells;
            const double pressure=p.initial_pressures.empty()?(1-w)*impl_->pressure[a]+w*impl_->pressure[b]:p.initial_pressures[j];
            require(positive(pressure),"initial absolute pipe pressure must be positive");
            if(j==0||j==cells) {
                const double endpoint=impl_->pressure[j==0?a:b];
                require(std::abs(pressure-endpoint)<=64*std::numeric_limits<double>::epsilon()*endpoint,"initial pipe endpoint pressure disagrees with its node");
            }
            s.pressure[j]=pressure;
            const double mach=std::abs(p.initial_mass_flow)*speed/(s.area*pressure);
            require(std::isfinite(mach)&&mach<=o.max_mach,"initial Mach number exceeds max_mach for this model without convective inertia");
            diag_.max_mach=std::max(diag_.max_mach,mach);
        }
        const double coefficient=p.friction*impl_->b2/(2*p.diameter*s.area);
        require(std::isfinite(coefficient),"invalid Darcy source coefficient");
        impl_->source_coefficient.push_back(coefficient);
        impl_->base_dt=std::min(impl_->base_dt,s.dx/s.speed);
        impl_->endpoints.push_back({a,b});state_.push_back(std::move(s));
    }
    // An ideal zero-volume compressor-only cycle leaves circulation arbitrary.
    // A compressor component with two prescribed pressures also has a free
    // external-throughflow. Reject these underdetermined topologies explicitly.
    std::vector<int> parent(net_.nodes.size()),pressure_nodes(net_.nodes.size());
    for(std::size_t i=0;i<parent.size();++i) {parent[i]=int(i);pressure_nodes[i]=net_.nodes[i].kind==Kind::Pressure;}
    auto root=[&](int i) {while(parent[i]!=i) i=parent[i];return i;};
    std::unordered_map<std::string,int> compressor_ids;
    for(const auto& c:net_.compressors) {
        require(!c.id.empty()&&compressor_ids.emplace(c.id,int(compressor_ids.size())).second,"compressor ids must be nonempty and unique");
        require(ids.count(c.start)&&ids.count(c.end),"compressor refers to an unknown endpoint");
        const int a=ids.at(c.start),b=ids.at(c.end),ra=root(a),rb=root(b);
        require(ra!=rb,"compressor-only cycles/self-loops have undetermined flow");
        require(pressure_nodes[ra]+pressure_nodes[rb]<=1,"compressor-only component cannot join two prescribed-pressure nodes");
        parent[rb]=ra;pressure_nodes[ra]+=pressure_nodes[rb];
        validate_series(c.ratio);
        require(c.ratio.times.front()<=0&&c.ratio.times.back()>=o.duration,"compressor ratio must cover [0,duration]");
        for(double ratio:c.ratio.values) require(ratio>=1,"compressor pressure ratio must be finite and at least one");
        require(std::isfinite(c.initial_mass_flow),"compressor initial flow must be finite");
        require(c.allow_reverse_flow||c.initial_mass_flow>=0,"reverse compressor initial flow requires allow_reverse_flow");
        const double ratio=c.ratio.at(0),target=ratio*impl_->pressure[a];
        require(std::isfinite(target)&&std::abs(impl_->pressure[b]-target)<=128*std::numeric_limits<double>::epsilon()*std::max(target,impl_->pressure[b]),"initial compressor pressures disagree with ratio at t=0");
        ++degree[a];++degree[b];balance[a]+=c.initial_mass_flow;balance[b]-=c.initial_mass_flow;
        flow_scale=std::max(flow_scale,std::abs(c.initial_mass_flow));
        impl_->compressor_endpoints.push_back({a,b});
        compressors_.push_back({c.id,c.initial_mass_flow,ratio,impl_->pressure[a],impl_->pressure[b]});
    }
    for(std::size_t i=0;i<net_.nodes.size();++i) {
        require(degree[i]>0,"isolated node has no connected pipe");
        if(net_.nodes[i].kind==Kind::Demand) {
            const double tol=o.absolute_tolerance+o.relative_tolerance*std::max(flow_scale,std::abs(net_.nodes[i].boundary.at(0)));
            require(std::abs(balance[i])<=tol,"initial mass flows disagree with a demand boundary");
        }
    }
    if(o.dt>0) impl_->base_dt=o.dt;
    require(positive(impl_->base_dt),"invalid base time step");
    diag_.gas_mass=total_mass(state_,impl_->b2);diag_.global_unknowns=net_.nodes.size()+net_.compressors.size();
    require(positive(diag_.gas_mass),"invalid initial gas inventory");
}
Solver::~Solver()=default;
const std::vector<double>& Solver::node_pressures() const {return impl_->pressure;}

void Solver::step(double dt) {
    require(positive(dt),"time step must be finite and positive");
    const double time=diag_.time+dt;
    require(std::isfinite(time)&&time>diag_.time,"time step does not advance finite time");
    const auto& o=net_.options;const auto count=net_.nodes.size(),total=count+net_.compressors.size();
    std::vector<double> bc(count),admittance(count,0);
    std::vector<double> ratios(net_.compressors.size());
    double flow_scale=1;
    for(std::size_t i=0;i<count;++i) {
        bc[i]=interpolate_series(net_.nodes[i].boundary,time);
        if(net_.nodes[i].kind==Kind::Demand) flow_scale=std::max(flow_scale,std::abs(bc[i]));
    }
    for(const auto& s:state_) for(double m:s.mass_flow) flow_scale=std::max(flow_scale,std::abs(m));
    for(std::size_t k=0;k<ratios.size();++k) {
        ratios[k]=interpolate_series(net_.compressors[k].ratio,time);
        flow_scale=std::max(flow_scale,std::abs(compressors_[k].mass_flow));
    }
    const double tolerance=o.absolute_tolerance+o.relative_tolerance*flow_scale;
    auto source=[&](std::size_t k,double m,double p) {
        const double result=impl_->source_coefficient[k]*(m*std::abs(m)/p);
        require(std::isfinite(result),"non-finite Darcy source");return result;
    };
    struct Flow {double mass,gm,gp;};
    auto inverse=[&](std::size_t k,double rhs,double p)->Flow {
        require(std::isfinite(rhs)&&positive(p),"invalid characteristic inverse data");
        const double r=.5*dt*impl_->source_coefficient[k]/p;
        const double disc=1+4*r*std::abs(rhs);
        require(std::isfinite(disc),"characteristic inverse exceeds floating-point range");
        const double m=rhs/(.5+.5*std::sqrt(disc));
        return {m,1+2*r*std::abs(m),-r*m*std::abs(m)/p};
    };
#if NET_WORK
    auto& blocks=impl_->blocks;if(blocks.size()!=state_.size()) blocks.resize(state_.size());
#else
    std::vector<PrcBlock> blocks(state_.size());
#endif
    double max_cfl=0;
    for(std::size_t k=0;k<state_.size();++k) {
        const auto& s=state_[k];auto& c=blocks[k];const auto last=s.pressure.size()-1;
        const double alpha=s.speed*dt/s.dx,Y=s.area/s.speed;
        max_cfl=std::max(max_cfl,alpha);
        c.plus.resize(last+1);c.minus.resize(last+1);
        if(o.explicit_moc) {
            require(alpha<=1+1e-10,"explicit MOC requires CFL <= 1 on every pipe");
            c.k=Y;c.ell=0;
            const double w=std::min(1.,alpha);
            // Trace x +/- b*dt on the old-time grid; interpolate p and mass
            // flow, then evaluate the same nonlinear Darcy source at the foot.
            for(std::size_t j=1;j<=last;++j) {
                const double p=(1-w)*s.pressure[j]+w*s.pressure[j-1];
                const double m=(1-w)*s.mass_flow[j]+w*s.mass_flow[j-1];
                c.plus[j]=Y*p+m-.5*dt*source(k,m,p);
            }
            for(std::size_t j=0;j<last;++j) {
                const double p=(1-w)*s.pressure[j]+w*s.pressure[j+1];
                const double m=(1-w)*s.mass_flow[j]+w*s.mass_flow[j+1];
                c.minus[j]=-Y*p+m-.5*dt*source(k,m,p);
            }
        } else {
            c.k=Y*(alpha+1/alpha)/2;c.ell=Y*(alpha-1/alpha)/2;
            require(std::isfinite(c.k)&&c.k>std::abs(c.ell),"CFL is outside the numerically resolved coefficient range");
            for(std::size_t j=1;j<=last;++j)
                c.plus[j]=c.k*s.pressure[j-1]-c.ell*s.pressure[j]+s.mass_flow[j-1]-.5*dt*source(k,s.mass_flow[j-1],s.pressure[j-1]);
            for(std::size_t j=0;j<last;++j)
                c.minus[j]=-c.k*s.pressure[j+1]+c.ell*s.pressure[j]+s.mass_flow[j+1]-.5*dt*source(k,s.mass_flow[j+1],s.pressure[j+1]);
        }
        c.matrix={c.k,-c.ell,-c.ell,c.k};c.rhs={c.minus[0],-c.plus[last]};
        if(last>1) {
            const auto size=last-1;
            c.particular.resize(size);c.left.assign(size,0);c.right.assign(size,0);
            for(std::size_t j=0;j<size;++j) c.particular[j]=c.plus[j+1]-c.minus[j+1];
            if(o.explicit_moc) {
                // Independent local pressure update: no tridiagonal factor or
                // Schur operation is performed for the MOC interior.
                for(auto& value:c.particular) value/=(2*c.k);
            } else {
                c.left.front()=c.ell;c.right.back()=c.ell;
#if NET_WORK
                {   // one elimination, three right-hand sides; per right-hand side the operations of tridiagonal()
                    auto& upper=impl_->tu;upper.resize(size);double pivot=2*c.k;
                    for(std::size_t i=0;i<size;++i) {
                        if(i) {pivot=2*c.k+c.ell*upper[i-1];c.particular[i]+=c.ell*c.particular[i-1];c.left[i]+=c.ell*c.left[i-1];c.right[i]+=c.ell*c.right[i-1];}
                        require(positive(pivot),"invalid interior pressure pivot");
                        upper[i]=-c.ell/pivot;c.particular[i]/=pivot;c.left[i]/=pivot;c.right[i]/=pivot;
                    }
                    for(std::size_t j=size-1;j>0;--j) {c.particular[j-1]-=upper[j-1]*c.particular[j];c.left[j-1]-=upper[j-1]*c.left[j];c.right[j-1]-=upper[j-1]*c.right[j];}
                }
#else
                c.particular=tridiagonal(c.k,c.ell,std::move(c.particular));
                c.left=tridiagonal(c.k,c.ell,std::move(c.left));c.right=tridiagonal(c.k,c.ell,std::move(c.right));
#endif
                c.matrix={c.k-c.ell*c.left.front(),-c.ell*c.right.front(),-c.ell*c.left.back(),c.k-c.ell*c.right.back()};
                c.rhs[0]-=c.ell*c.particular.front();c.rhs[1]-=c.ell*c.particular.back();
            }
        }
        admittance[impl_->endpoints[k][0]]+=c.k;admittance[impl_->endpoints[k][1]]+=c.k;
    }
    // A supply attached only to a compressor has no acoustic port of its own.
    // Propagate a dimensional row scale from a pipe in its compressor component.
    for(std::size_t pass=0;pass<count;++pass) {
        bool changed=false;
        for(const auto& ids:impl_->compressor_endpoints) {
            if(admittance[ids[0]]==0&&admittance[ids[1]]>0) {admittance[ids[0]]=admittance[ids[1]];changed=true;}
            if(admittance[ids[1]]==0&&admittance[ids[0]]>0) {admittance[ids[1]]=admittance[ids[0]];changed=true;}
        }
        if(!changed) break;
    }
    for(double a:admittance) require(positive(a),"compressor component has no connected pipe / invalid pressure row scale");
    auto evaluate=[&](const Eigen::VectorXd& x,Eigen::VectorXd& residual,Sparse* jacobian)->bool {
        if(!x.allFinite()||(x.head(count).array()<=0).any()) return false;
#if NET_WORK
        residual.setZero(total);auto& entries=impl_->entries;entries.clear();
#else
        residual=Eigen::VectorXd::Zero(total);std::vector<Triplet> entries;
#endif
        auto add=[&](int row,int col,double value) {if(jacobian&&value!=0) entries.emplace_back(row,col,value);};
        for(std::size_t i=0;i<count;++i) {
            if(net_.nodes[i].kind==Kind::Pressure) {
                residual[i]=(x[i]-bc[i])*admittance[i]/tolerance;
                add(int(i),int(i),admittance[i]/tolerance);
            } else residual[i]=bc[i]/tolerance;
        }
        for(std::size_t k=0;k<blocks.size();++k) {
            const auto& c=blocks[k];const auto ids=impl_->endpoints[k];
            for(int side=0;side<2;++side) {
                const int row=ids[side];if(net_.nodes[row].kind==Kind::Pressure) continue;
                const auto q=inverse(k,c.matrix[2*side]*x[ids[0]]+c.matrix[2*side+1]*x[ids[1]]+c.rhs[side],x[row]);
                residual[row]+=q.mass/tolerance;
                for(int j=0;j<2;++j) add(row,ids[j],c.matrix[2*side+j]/(q.gm*tolerance));
                // G_p is evaluated at this port's own absolute pressure.
                add(row,row,-q.gp/(q.gm*tolerance));
            }
        }
        for(std::size_t k=0;k<ratios.size();++k) {
            const auto ids=impl_->compressor_endpoints[k];const int column=int(count+k);
            for(int side=0;side<2;++side) if(net_.nodes[ids[side]].kind==Kind::Demand) {
                const double sign=side==0?1:-1;
                residual[ids[side]]+=sign*x[column]/tolerance;add(ids[side],column,sign/tolerance);
            }
            const double scale=std::min(admittance[ids[0]],admittance[ids[1]])/tolerance;
            residual[column]=(x[ids[1]]-ratios[k]*x[ids[0]])*scale;
            add(column,ids[1],scale);add(column,ids[0],-ratios[k]*scale);
        }
#if NET_DENSE
        if(jacobian&&total<=NET_DENSE_MAX) {auto& dj=impl_->dj;dj.setZero(total,total);for(const auto& t:entries) dj(t.row(),t.col())+=t.value();}
        else
#endif
        if(jacobian) {jacobian->resize(total,total);jacobian->setFromTriplets(entries.begin(),entries.end());jacobian->makeCompressed();}
        return residual.allFinite();
    };
    Eigen::VectorXd x(total);for(std::size_t i=0;i<count;++i) x[i]=impl_->pressure[i];
    for(std::size_t k=0;k<compressors_.size();++k) x[count+k]=compressors_[k].mass_flow;
    bool solved=false;int iterations=0;
    Eigen::VectorXd residual,trial,r;Sparse jacobian;
    for(;iterations<o.max_iterations;++iterations) {
        require(evaluate(x,residual,&jacobian),"non-finite endpoint residual");
        const double norm=residual.lpNorm<Eigen::Infinity>();
        if(norm<.05) {solved=true;break;}
        Eigen::VectorXd change;
#if NET_DENSE
        if(total<=NET_DENSE_MAX) {
            impl_->dlu.compute(impl_->dj);++impl_->factorizations;
            change=impl_->dlu.solve(-residual);
            require(change.allFinite(),"endpoint linear solve failed");
            require((impl_->dj*change+residual).lpNorm<Eigen::Infinity>()<=1e-8*(1+norm),"endpoint linearized residual exceeds tolerance");
        } else
#endif
        {
        auto& lu=impl_->lu;
#if NET_PAT
        // compute() = analyzePattern() + factorize(); repeat the analysis only when the pattern changes.
        const bool same=impl_->pattern&&jacobian.rows()==impl_->pat.rows()&&jacobian.nonZeros()==impl_->pat.nonZeros()
            &&std::equal(jacobian.outerIndexPtr(),jacobian.outerIndexPtr()+jacobian.outerSize()+1,impl_->pat.outerIndexPtr())
            &&std::equal(jacobian.innerIndexPtr(),jacobian.innerIndexPtr()+jacobian.nonZeros(),impl_->pat.innerIndexPtr());
        if(!same) {lu.analyzePattern(jacobian);impl_->pat=jacobian;impl_->pattern=true;++impl_->analyses;}
        lu.factorize(jacobian);++impl_->factorizations;
#else
        if(!impl_->pattern){lu.analyzePattern(jacobian);impl_->pattern=true;++impl_->analyses;}lu.factorize(jacobian);++impl_->factorizations;
#endif
        require(lu.info()==Eigen::Success,"endpoint Jacobian factorization failed");
        change=lu.solve(-residual);
        require(lu.info()==Eigen::Success&&change.allFinite(),"endpoint linear solve failed");
        require((jacobian*change+residual).lpNorm<Eigen::Infinity>()<=1e-8*(1+norm),"endpoint linearized residual exceeds tolerance");
        }
        bool accepted=false;double damping=1,rnorm=0;
        for(int j=0;j<40;++j,damping*=.5) {
            trial=x+damping*change;
            if(evaluate(trial,r,nullptr)&&((rnorm=r.lpNorm<Eigen::Infinity>())<norm*(1-1e-4*damping)||rnorm<.05)) {
                x.swap(trial);accepted=true;break;
            }
        }
        require(accepted,"endpoint line search failed; state was not advanced");
#if NET_NEWT
        // The accepted trial carries its residual; when it meets the criterion the original loop
        // would only re-evaluate the same point (and assemble a Jacobian) before stopping.
        if(rnorm<.05) {++iterations;solved=true;break;}
#endif
    }
    // A final evaluation permits the last allowed Newton update to converge.
    if(!solved) {Eigen::VectorXd r;solved=evaluate(x,r,nullptr)&&r.lpNorm<Eigen::Infinity>()<.05;}
    require(solved,"endpoint Newton iteration limit reached; state was not advanced");
#if NET_WORK
    auto& next=impl_->scratch;if(next.size()!=state_.size()) next=state_;
#else
    auto next=state_;
#endif
    double max_characteristic=0,max_flow=0,max_mach=0,correction=0;
    for(std::size_t k=0;k<next.size();++k) {
        auto& s=next[k];const auto& c=blocks[k];const auto ids=impl_->endpoints[k];const auto last=s.pressure.size()-1;
        s.pressure.front()=x[ids[0]];s.pressure.back()=x[ids[1]];
        for(std::size_t j=1;j<last;++j) s.pressure[j]=c.particular[j-1]+c.left[j-1]*s.pressure.front()+c.right[j-1]*s.pressure.back();
        for(std::size_t j=0;j<=last;++j) {
            require(positive(s.pressure[j]),"nonpositive reconstructed absolute pressure; state was not advanced");
            double ml=0,mr=0;
            if(j>0) ml=inverse(k,c.plus[j]-c.k*s.pressure[j]+c.ell*s.pressure[j-1],s.pressure[j]).mass;
            if(j<last) mr=inverse(k,c.minus[j]+c.k*s.pressure[j]-c.ell*s.pressure[j+1],s.pressure[j]).mass;
            const double m=j==0?mr:(j==last?ml:.5*(ml+mr));
            require(std::isfinite(m),"non-finite reconstructed mass flow");s.mass_flow[j]=m;
            const double g=m+.5*dt*source(k,m,s.pressure[j]);
            if(j>0) max_characteristic=std::max(max_characteristic,std::abs(g-(c.plus[j]-c.k*s.pressure[j]+c.ell*s.pressure[j-1])));
            if(j<last) max_characteristic=std::max(max_characteristic,std::abs(g-(c.minus[j]+c.k*s.pressure[j]-c.ell*s.pressure[j+1])));
            max_flow=std::max(max_flow,std::abs(m));
            const double mach=std::abs(m)*s.speed/(s.area*s.pressure[j]);
            require(std::isfinite(mach)&&mach<=o.max_mach,"computed Mach number exceeds max_mach; state was not advanced");
            max_mach=std::max(max_mach,mach);
        }
        const auto& old=state_[k];
        const double old_difference=source(k,old.mass_flow.back(),old.pressure.back())-source(k,old.mass_flow.front(),old.pressure.front());
        const double new_difference=source(k,s.mass_flow.back(),s.pressure.back())-source(k,s.mass_flow.front(),s.pressure.front());
        correction-=.25*dt*dt*(new_difference-old_difference);
    }
    // Independent endpoint and external-boundary mass audit from reconstructed fields.
    std::vector<double> old_flux(count),new_flux(count);
    for(std::size_t k=0;k<next.size();++k) {
        const auto ids=impl_->endpoints[k];
        old_flux[ids[0]]+=state_[k].mass_flow.front();old_flux[ids[1]]-=state_[k].mass_flow.back();
        new_flux[ids[0]]+=next[k].mass_flow.front();new_flux[ids[1]]-=next[k].mass_flow.back();
    }
    auto next_compressors=compressors_;
    double compressor_pressure_residual=0;
    for(std::size_t k=0;k<next_compressors.size();++k) {
        const auto ids=impl_->compressor_endpoints[k];const double q=x[count+k];
        old_flux[ids[0]]+=compressors_[k].mass_flow;old_flux[ids[1]]-=compressors_[k].mass_flow;
        new_flux[ids[0]]+=q;new_flux[ids[1]]-=q;max_flow=std::max(max_flow,std::abs(q));
        const double residual=std::abs(x[ids[1]]-ratios[k]*x[ids[0]]);
        compressor_pressure_residual=std::max(compressor_pressure_residual,residual);
        require(residual*std::min(admittance[ids[0]],admittance[ids[1]])<=tolerance,"compressor pressure-ratio residual exceeds tolerance");
        require(net_.compressors[k].allow_reverse_flow||q>=-tolerance,"reverse compressor flow requires allow_reverse_flow; state was not advanced");
        next_compressors[k]={net_.compressors[k].id,q,ratios[k],x[ids[0]],x[ids[1]]};
    }
    double endpoint=0,pressure_residual=0,external_old=0,external_new=0;
    for(std::size_t i=0;i<count;++i) {
        if(net_.nodes[i].kind==Kind::Demand) {
            endpoint=std::max(endpoint,std::abs(new_flux[i]+bc[i]));
            external_old-=interpolate_series(net_.nodes[i].boundary,diag_.time);external_new-=bc[i];
        } else {
            pressure_residual=std::max(pressure_residual,std::abs(x[i]-bc[i]));
            external_old+=old_flux[i];external_new+=new_flux[i];
        }
    }
    const double final_tol=o.absolute_tolerance+o.relative_tolerance*std::max(flow_scale,max_flow);
    require(max_characteristic<=final_tol,"reconstructed characteristic residual exceeds tolerance");
    require(endpoint<=final_tol,"reconstructed endpoint mass residual exceeds tolerance");
    for(std::size_t i=0;i<count;++i) if(net_.nodes[i].kind==Kind::Pressure)
        require(std::abs(x[i]-bc[i])*admittance[i]<=final_tol,"prescribed pressure residual exceeds tolerance");
    Diagnostics d=diag_;d.time=time;d.dt=dt;++d.steps;d.last_newton_iterations=iterations;
    d.max_cfl=std::max(d.max_cfl,max_cfl);d.max_mach=std::max(d.max_mach,max_mach);
    d.max_characteristic_residual=std::max(d.max_characteristic_residual,max_characteristic);
    d.max_endpoint_residual=std::max(d.max_endpoint_residual,endpoint);
    d.max_pressure_boundary_residual=std::max(d.max_pressure_boundary_residual,pressure_residual);
    d.max_compressor_pressure_residual=std::max(d.max_compressor_pressure_residual,compressor_pressure_residual);
    d.gas_mass=total_mass(next,impl_->b2);
    d.boundary_mass_increment=.5*dt*(external_old+external_new);
    d.crossed_source_correction=correction;
    d.physical_mass_residual=mass_change(state_,next,impl_->b2)-d.boundary_mass_increment;
    d.corrected_mass_residual=d.physical_mass_residual-correction;
    d.max_abs_physical_mass_residual=std::max(d.max_abs_physical_mass_residual,std::abs(d.physical_mass_residual));
    d.max_abs_corrected_mass_residual=std::max(d.max_abs_corrected_mass_residual,std::abs(d.corrected_mass_residual));
    // Include summation/Schur roundoff and the bounded initial/endpoint tolerances.
    const double storage_tolerance=64*std::numeric_limits<double>::epsilon()*(d.gas_mass+diag_.gas_mass)+dt*final_tol*count;
    if(!o.explicit_moc)
        require(positive(d.gas_mass)&&std::isfinite(d.corrected_mass_residual)&&std::abs(d.corrected_mass_residual)<=storage_tolerance,"crossed-source storage identity exceeds tolerance; state was not advanced");
    else
        require(positive(d.gas_mass)&&std::isfinite(d.physical_mass_residual),"non-finite MOC physical inventory audit");
    // The PRC crossed-source identity is not asserted for interpolated MOC.
    // Its physical inventory residual is still computed and reported unchanged.
    for(std::size_t i=0;i<count;++i) impl_->pressure[i]=x[i];
#if NET_WORK
    state_.swap(next);compressors_=std::move(next_compressors);diag_=d;
#else
    state_=std::move(next);compressors_=std::move(next_compressors);diag_=d;
#endif
}
void Solver::run(const std::function<void(const Solver&)>& observer) {
    if(observer) observer(*this);
    const double start=diag_.time,end=net_.options.duration;
    std::size_t index=0;
    while(diag_.time<end) {
        const double target=std::min(end,start+(++index)*impl_->base_dt);
        step(target-diag_.time);diag_.time=target;
        if(observer) observer(*this);
    }
}
}
