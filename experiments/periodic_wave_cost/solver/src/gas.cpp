#include "v50/gas.hpp"
#include "v50/gas_composition.hpp"
#include <Eigen/SparseLU>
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
std::vector<double> tridiagonal_variable(const std::vector<double>& diagonal,
        const std::vector<double>& lower,const std::vector<double>& upper,std::vector<double> rhs) {
    if(rhs.empty()) return rhs;
    std::vector<double> c(rhs.size());
    for(std::size_t i=0;i<rhs.size();++i) {
        const double pivot=diagonal[i]-(i?lower[i]*c[i-1]:0);
        require(positive(pivot),"invalid variable-EOS interior pressure pivot");
        rhs[i]=(rhs[i]-(i?lower[i]*rhs[i-1]:0))/pivot;c[i]=upper[i]/pivot;
    }
    for(std::size_t j=rhs.size()-1;j>0;--j) rhs[j-1]-=c[j-1]*rhs[j];
    return rhs;
}
// Returns f and df/dRe; the transition uses the same linear 2300--4000
// interpolation as the water implementation. This is a declared closure.
std::array<double,2> colebrook(double re,double relative_roughness) {
    auto turbulent=[&](double r) {
        double y=-1.8*std::log10(std::pow(relative_roughness/3.7,1.11)+6.9/r);
        for(int i=0;i<40;++i) {
            const double term=relative_roughness/3.7+2.51*y/r;
            const double derivative=1+2*2.51/(r*std::log(10.)*term);
            const double step=(y+2*std::log10(term))/derivative;y-=step;
            if(std::abs(step)<1e-13) break;
        }
        const double term=relative_roughness/3.7+2.51*y/r;
        const double dy=(2*2.51*y/(r*r*std::log(10.)*term))/(1+2*2.51/(r*std::log(10.)*term));
        return std::array<double,2>{1/(y*y),-2*dy/(y*y*y)};
    };
    if(re<=2300) return {64/re,-64/(re*re)}; // zero handled by source's analytic laminar limit
    if(re<4000) {
        const double f0=64./2300,f1=turbulent(4000)[0],slope=(f1-f0)/1700;
        return {f0+(re-2300)*slope,slope};
    }
    return turbulent(re);
}
double total_mass(const std::vector<State>& states,double b2,const IsothermalEOS* eos,const MixtureIsothermalEOS* mixture=nullptr) {
    if(mixture) {long double mass=0;for(const auto& s:states)for(std::size_t j=0;j<s.pressure.size();++j)mass+=s.area*s.dx*(j==0||j+1==s.pressure.size()?.5L:1.L)*mixture->evaluate(s.pressure[j],s.y[j]).density;return static_cast<double>(mass);}
    if(eos) {
        long double mass=0;
        for(const auto& s:states) for(std::size_t j=0;j<s.pressure.size();++j)
            mass+=s.area*s.dx*(j==0||j+1==s.pressure.size()?.5L:1.L)*eos->evaluate(s.pressure[j]).density;
        return static_cast<double>(mass);
    }
    long double mass=0;
    for(const auto& s:states) {
        long double sum=.5L*(s.pressure.front()+s.pressure.back());
        for(std::size_t j=1;j+1<s.pressure.size();++j) sum+=s.pressure[j];
        mass+=s.area*s.dx/b2*sum;
    }
    return static_cast<double>(mass);
}
double mass_change(const std::vector<State>& old,const std::vector<State>& next,double b2,const IsothermalEOS* eos,const MixtureIsothermalEOS* mixture=nullptr) {
    if(mixture) {long double change=0;for(std::size_t k=0;k<old.size();++k)for(std::size_t j=0;j<old[k].pressure.size();++j)change+=old[k].area*old[k].dx*(j==0||j+1==old[k].pressure.size()?.5L:1.L)*(static_cast<long double>(mixture->evaluate(next[k].pressure[j],next[k].y[j]).density)-mixture->evaluate(old[k].pressure[j],old[k].y[j]).density);return static_cast<double>(change);}
    if(eos) {
        long double change=0;
        for(std::size_t k=0;k<old.size();++k) for(std::size_t j=0;j<old[k].pressure.size();++j)
            change+=old[k].area*old[k].dx*(j==0||j+1==old[k].pressure.size()?.5L:1.L)*eos->density_change(old[k].pressure[j],next[k].pressure[j]);
        return static_cast<double>(change);
    }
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
    std::vector<std::array<int,2>> endpoints;
    std::vector<std::array<int,2>> compressor_endpoints;
    std::vector<double> pressure,source_coefficient,gravity_coefficient,node_y;
};
Solver::Solver(Network n):net_(std::move(n)),impl_(std::make_unique<Impl>()) {
    const auto& o=net_.options;
    require(!(net_.eos&&net_.mixture_eos),"fixed and mixture EOS are mutually exclusive");
    require(!o.explicit_moc||(!net_.mixture_eos&&o.property_update==PropertyUpdate::FrozenFoot),"explicit MOC requires fixed composition and FrozenFoot property_update");
    if(net_.mixture_eos) require(std::abs(net_.mixture_eos->metadata().temperature_k-o.temperature)<=1e-10*o.temperature&&std::abs(net_.mixture_eos->base_molar_mass()-o.molar_mass)<=1e-10*o.molar_mass,"mixture EOS metadata disagree with options");
    require(std::isfinite(o.dt)&&o.dt>=0,"dt must be finite and nonnegative (zero selects the minimum acoustic cell travel time)");
    require(std::isfinite(o.duration)&&o.duration>=0,"duration must be finite and nonnegative");
    require(positive(o.temperature)&&positive(o.molar_mass)&&positive(o.gas_constant),"temperature, molar mass and gas constant must be finite and positive");
    require(positive(o.max_mach)&&o.max_mach<=1,"max_mach must be in (0,1]");
    require(o.reaches>0&&o.max_iterations>0&&o.max_iterations<=1000,"reaches and bounded iteration count must be positive");
    require(positive(o.absolute_tolerance)&&std::isfinite(o.relative_tolerance)&&o.relative_tolerance>=0,"invalid nonlinear residual tolerances");
    require(o.max_property_iterations>0&&o.max_property_iterations<=1000&&positive(o.property_relative_tolerance),"invalid material iteration controls");
    require(o.property_update==PropertyUpdate::FrozenFoot||!net_.mixture_eos,"shared-cell experimental material update supports fixed composition only");
    if(o.include_gravity) require(positive(o.gravity),"gravity must be finite and positive when enabled");
    require(!net_.nodes.empty()&&!net_.pipes.empty(),"network needs nodes and pipes");
    impl_->b2=o.gas_constant*o.temperature/o.molar_mass;
    require(positive(impl_->b2),"invalid ideal-isothermal wave speed");
    const double speed=std::sqrt(impl_->b2);
    if(net_.eos) {
        const auto& meta=net_.eos->metadata();
        require(std::abs(meta.temperature_k-o.temperature)<=1e-10*o.temperature&&
                std::abs(meta.molar_mass_kg_mol-o.molar_mass)<=1e-10*o.molar_mass,
                "EOS metadata temperature/molar mass disagree with options");
    }
    std::unordered_map<std::string,int> ids,pipe_ids;
    std::vector<int> degree(net_.nodes.size());
    std::vector<double> balance(net_.nodes.size());
    for(std::size_t i=0;i<net_.nodes.size();++i) {
        const auto& a=net_.nodes[i];
        require(!a.id.empty()&&ids.emplace(a.id,int(i)).second,"node ids must be nonempty and unique");
        require(a.kind==Kind::Pressure||a.kind==Kind::Demand,"unsupported node kind");
        require(positive(a.initial_pressure),"initial absolute node pressure must be positive");
        require(std::isfinite(a.elevation),"node elevation must be finite");
        if(net_.eos) net_.eos->evaluate(a.initial_pressure);
        if(net_.mixture_eos) {net_.mixture_eos->evaluate(a.initial_pressure,a.initial_y);validate_series(a.supply_y);require(a.supply_y.times.front()<=0&&a.supply_y.times.back()>=o.duration,"supply composition must cover run");for(double y:a.supply_y.values)net_.mixture_eos->evaluate(a.initial_pressure,y);impl_->node_y.push_back(a.initial_y);}
        validate_series(a.boundary);
        require(a.boundary.times.front()<=0&&a.boundary.times.back()>=o.duration,"each boundary series must cover [0,duration]");
        if(a.kind==Kind::Pressure) {
            for(double p:a.boundary.values) {require(positive(p),"prescribed absolute pressure must be positive");if(net_.eos) net_.eos->evaluate(p);}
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
        require(p.friction_model==FrictionModel::Fixed||p.friction_model==FrictionModel::Colebrook,"unsupported gas friction model");
        require(positive(p.efficiency),"pipe efficiency must be positive");
        if(p.friction_model==FrictionModel::Colebrook)
            require(positive(p.dynamic_viscosity)&&std::isfinite(p.roughness)&&p.roughness>=0&&p.roughness<p.diameter,"invalid Colebrook viscosity or roughness");
        require(std::isfinite(p.initial_mass_flow)&&p.reaches>=0,"invalid initial mass flow or reach count");
        const int cells=p.reaches>0?p.reaches:o.reaches;
        const int a=ids.at(p.start),b=ids.at(p.end);++degree[a];++degree[b];
        balance[a]+=p.initial_mass_flow;balance[b]-=p.initial_mass_flow;
        flow_scale=std::max(flow_scale,std::abs(p.initial_mass_flow));
        State s;s.id=p.id;s.area=pi*p.diameter*p.diameter/4;s.dx=p.length/cells;s.speed=net_.eos?0:speed;
        require(positive(s.area)&&positive(s.dx),"unresolved pipe geometry");
        if(o.include_gravity) {
            const double dz=net_.nodes[b].elevation-net_.nodes[a].elevation;
            require(std::isfinite(dz)&&std::abs(dz)<=p.length*(1+64*std::numeric_limits<double>::epsilon()),"pipe elevation change exceeds pipe length");
            const double coefficient=s.area*o.gravity*(dz/p.length);
            require(std::isfinite(coefficient),"invalid gravity source coefficient");
            impl_->gravity_coefficient.push_back(coefficient);
        }
        s.pressure.resize(static_cast<std::size_t>(cells)+1);s.mass_flow.assign(s.pressure.size(),p.initial_mass_flow);
        if(net_.mixture_eos) {require(p.initial_y.size()==s.pressure.size(),"initial_y must contain reaches+1 values");s.y=p.initial_y;s.speed=0;}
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
            double mach=std::abs(p.initial_mass_flow)*speed/(s.area*pressure);
            if(net_.eos) {
                const auto e=net_.eos->evaluate(pressure);const double local_speed=std::sqrt(e.isothermal_speed_squared);
                s.speed=std::max(s.speed,local_speed);mach=std::abs(p.initial_mass_flow)/(s.area*e.density*local_speed);
            }
            if(net_.mixture_eos) {const auto e=net_.mixture_eos->evaluate(pressure,s.y[j]);const double local_speed=std::sqrt(e.isothermal_speed_squared);s.speed=std::max(s.speed,local_speed);mach=std::abs(p.initial_mass_flow)/(s.area*e.density*local_speed);}
            require(std::isfinite(mach)&&mach<=o.max_mach,"initial Mach number exceeds max_mach for this model without convective inertia");
            diag_.max_mach=std::max(diag_.max_mach,mach);
        }
        const double coefficient=p.friction*impl_->b2/(2*p.diameter*s.area*p.efficiency);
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
    diag_.gas_mass=total_mass(state_,impl_->b2,net_.eos.get(),net_.mixture_eos.get());diag_.global_unknowns=net_.nodes.size()+net_.compressors.size();
    diag_.has_prc_mass_identity=!o.explicit_moc;
    require(positive(diag_.gas_mass),"invalid initial gas inventory");
    if(net_.mixture_eos) {species_.hydrogen_mass=hydrogen_inventory(net_,state_);species_.base_mass=diag_.gas_mass-species_.hydrogen_mass;}
}
Solver::~Solver()=default;
const std::vector<double>& Solver::node_pressures() const {return impl_->pressure;}
const std::vector<double>& Solver::node_mole_fractions() const {return impl_->node_y;}

void Solver::step(double dt) {
    if(net_.options.property_update!=PropertyUpdate::FrozenFoot) {step_shared(dt);return;}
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
    CompositionCandidate composition;
    if(net_.mixture_eos) composition=transport_composition(net_,state_,compressors_,impl_->node_y,impl_->endpoints,impl_->compressor_endpoints,diag_.time,dt);
    auto material=[&](std::size_t k,std::size_t j,double p) {
        if(net_.mixture_eos)return net_.mixture_eos->evaluate(p,composition.pipes[k].y[j]);
        return net_.eos?net_.eos->evaluate(p):EosPoint{p/impl_->b2,1/impl_->b2,impl_->b2};
    };
    auto source_value=[&](std::size_t k,std::size_t j,double m,double pressure)->DarcySource {
        const auto& p=net_.pipes[k];
        if(!net_.eos&&!net_.mixture_eos&&p.friction_model==FrictionModel::Fixed) {
            const double coefficient=impl_->source_coefficient[k];
            const double value=coefficient*(m*std::abs(m)/pressure);
            return {value,2*coefficient*std::abs(m)/pressure,-value/pressure};
        }
        const auto e=material(k,j,pressure);double signed_fm2,derivative;
        if(p.friction_model==FrictionModel::Fixed) {
            signed_fm2=p.friction*m*std::abs(m);derivative=2*p.friction*std::abs(m);
        } else {
            const double reynolds_per_mass=p.diameter/(state_[k].area*p.dynamic_viscosity),re=std::abs(m)*reynolds_per_mass;
            if(re<=2300) {signed_fm2=64*m/reynolds_per_mass;derivative=64/reynolds_per_mass;}
            else {
                const auto f=colebrook(re,p.roughness/p.diameter);
                signed_fm2=f[0]*m*std::abs(m);derivative=std::abs(m)*(2*f[0]+f[1]*re);
            }
        }
        const double coefficient=1/(2*p.diameter*state_[k].area*p.efficiency*e.density),value=coefficient*signed_fm2;
        return {value,coefficient*derivative,-value*e.drho_dp/e.density};
    };
    auto source=[&](std::size_t k,std::size_t j,double m,double p) {
        double value=source_value(k,j,m,p).value;
        if(o.include_gravity) value+=impl_->gravity_coefficient[k]*material(k,j,p).density;
        require(std::isfinite(value),"non-finite momentum source");return value;
    };
    struct Flow {double mass,gm,gp;};
    auto inverse=[&](std::size_t k,std::size_t j,double rhs,double pressure,double direction=1)->Flow {
        require(std::isfinite(rhs)&&positive(pressure),"invalid characteristic inverse data");
        // Gravity is not odd in flow. Convert it to this port's orientation,
        // then invert only the monotone odd friction term at the new pressure.
        double gravity_gp=0;
        if(o.include_gravity) {
            const auto e=material(k,j,pressure);const double weight=.5*dt*direction*impl_->gravity_coefficient[k];
            rhs-=weight*e.density;gravity_gp=weight*e.drho_dp;
            require(std::isfinite(rhs)&&std::isfinite(gravity_gp),"non-finite gravity characteristic inverse");
        }
        const auto& p=net_.pipes[k];double m=0;
        if(p.friction_model==FrictionModel::Fixed) {
            const double r=(net_.eos||net_.mixture_eos)?.5*dt*p.friction/(2*p.diameter*state_[k].area*p.efficiency*material(k,j,pressure).density):.5*dt*impl_->source_coefficient[k]/pressure;
            const double disc=1+4*r*std::abs(rhs);
            require(std::isfinite(disc),"characteristic inverse exceeds floating-point range");
            m=rhs/(.5+.5*std::sqrt(disc));
            if(!net_.eos&&!net_.mixture_eos) return {m,1+2*r*std::abs(m),-r*m*std::abs(m)/pressure+gravity_gp};
        } else {
            double lo=0,hi=std::abs(rhs),magnitude=hi;
            bool converged=hi==0;
            for(int iter=0;iter<80&&!converged;++iter) {
                const auto src=source_value(k,j,magnitude,pressure);
                const double residual=magnitude+.5*dt*src.value-std::abs(rhs);
                if(std::abs(residual)<=4*std::numeric_limits<double>::epsilon()*(1+std::abs(rhs))) {converged=true;break;}
                if(residual>0) hi=magnitude;else lo=magnitude;
                const double candidate=magnitude-residual/(1+.5*dt*src.d_mass_flow);
                magnitude=candidate>lo&&candidate<hi?candidate:.5*(lo+hi);
            }
            require(converged,"Colebrook characteristic inverse did not converge");m=std::copysign(magnitude,rhs);
        }
        const auto src=source_value(k,j,m,pressure);
        require(std::isfinite(src.d_mass_flow)&&src.d_mass_flow>=0&&std::isfinite(src.d_pressure),"invalid source derivatives");
        return {m,1+.5*dt*src.d_mass_flow,.5*dt*src.d_pressure+gravity_gp};
    };
    struct Block {
        double k=0,ell=0;
        std::vector<double> kfoot,ellfoot,plus,minus,particular,left,right;
        std::array<double,4> matrix{};
        std::array<double,2> rhs{};
    };
    std::vector<Block> blocks(state_.size());
    double max_cfl=0;
    for(std::size_t k=0;k<state_.size();++k) {
        const auto& s=state_[k];auto& c=blocks[k];const auto last=s.pressure.size()-1;
        if(o.explicit_moc) {
            // Conventional fixed-grid MOC. Each characteristic uses the old
            // neighbouring speed and linearly interpolates its actual foot.
            // No wave-speed adjustment and no pipe-interior global solve.
            c.kfoot.resize(last+1);c.ellfoot.assign(last+1,0);
            std::vector<double> weights(last+1);
            for(std::size_t j=0;j<=last;++j) {
                const double speed=net_.eos?std::sqrt(material(k,j,s.pressure[j]).isothermal_speed_squared):s.speed;
                const double alpha=speed*dt/s.dx;
                require(std::isfinite(alpha)&&alpha>0&&alpha<=1+1e-10,"fixed-grid explicit MOC requires every local CFL <= 1; no wave-speed adjustment is applied");
                max_cfl=std::max(max_cfl,alpha);weights[j]=std::min(alpha,1.);
                c.kfoot[j]=s.area/speed;
            }
            c.plus.resize(last+1);c.minus.resize(last+1);
            for(std::size_t j=1;j<=last;++j) {
                const double w=weights[j-1];
                const double p=(1-w)*s.pressure[j]+w*s.pressure[j-1];
                const double m=(1-w)*s.mass_flow[j]+w*s.mass_flow[j-1];
                c.plus[j]=c.kfoot[j-1]*p+m-.5*dt*source(k,j-1,m,p);
            }
            for(std::size_t j=0;j<last;++j) {
                const double w=weights[j+1];
                const double p=(1-w)*s.pressure[j]+w*s.pressure[j+1];
                const double m=(1-w)*s.mass_flow[j]+w*s.mass_flow[j+1];
                c.minus[j]=-c.kfoot[j+1]*p+m-.5*dt*source(k,j+1,m,p);
            }
            c.matrix={c.kfoot[1],0,0,c.kfoot[last-1]};c.rhs={c.minus[0],-c.plus[last]};
            if(last>1) {
                const auto size=last-1;
                c.particular.resize(size);c.left.assign(size,0);c.right.assign(size,0);
                for(std::size_t j=0;j<size;++j)
                    c.particular[j]=(c.plus[j+1]-c.minus[j+1])/(c.kfoot[j]+c.kfoot[j+2]);
            }
        } else {
            const double alpha=s.speed*dt/s.dx,Y=s.area/s.speed;
            max_cfl=std::max(max_cfl,alpha);
            c.k=Y*(alpha+1/alpha)/2;c.ell=Y*(alpha-1/alpha)/2;
            require(std::isfinite(c.k)&&c.k>std::abs(c.ell),"CFL is outside the numerically resolved coefficient range");
            c.kfoot.assign(last+1,c.k);c.ellfoot.assign(last+1,c.ell);
            if(net_.eos||net_.mixture_eos) for(std::size_t j=0;j<=last;++j) {
                const auto e=material(k,j,s.pressure[j]);
                c.kfoot[j]=.5*s.area*(dt/s.dx+s.dx*e.drho_dp/dt);
                c.ellfoot[j]=.5*s.area*(dt/s.dx-s.dx*e.drho_dp/dt);
                require(std::isfinite(c.kfoot[j])&&c.kfoot[j]>std::abs(c.ellfoot[j]),"unresolved variable-EOS characteristic coefficient");
                max_cfl=std::max(max_cfl,std::sqrt(e.isothermal_speed_squared)*dt/s.dx);
            }
            c.plus.resize(last+1);c.minus.resize(last+1);
            for(std::size_t j=1;j<=last;++j)
                c.plus[j]=c.kfoot[j-1]*s.pressure[j-1]-c.ellfoot[j-1]*s.pressure[j]+s.mass_flow[j-1]-.5*dt*source(k,j-1,s.mass_flow[j-1],s.pressure[j-1]);
            for(std::size_t j=0;j<last;++j)
                c.minus[j]=-c.kfoot[j+1]*s.pressure[j+1]+c.ellfoot[j+1]*s.pressure[j]+s.mass_flow[j+1]-.5*dt*source(k,j+1,s.mass_flow[j+1],s.pressure[j+1]);
            if(net_.mixture_eos) {const double gamma=s.area*s.dx/dt;for(std::size_t j=1;j<=last;++j)c.plus[j]-=gamma*composition.pipes[k].drho_y[j];for(std::size_t j=0;j<last;++j)c.minus[j]+=gamma*composition.pipes[k].drho_y[j];}
            c.matrix={c.kfoot[1],-c.ellfoot[1],-c.ellfoot[last-1],c.kfoot[last-1]};c.rhs={c.minus[0],-c.plus[last]};
            if(last>1) {
                const auto size=last-1;
                c.particular.resize(size);c.left.assign(size,0);c.right.assign(size,0);
                for(std::size_t j=0;j<size;++j) c.particular[j]=c.plus[j+1]-c.minus[j+1];
                c.left.front()=c.ellfoot[0];c.right.back()=c.ellfoot[last];
                if(net_.eos||net_.mixture_eos) {
                    std::vector<double> diagonal(size),lower(size),upper(size);
                    for(std::size_t i=0;i<size;++i) {
                        diagonal[i]=c.kfoot[i]+c.kfoot[i+2];lower[i]=-c.ellfoot[i];upper[i]=-c.ellfoot[i+2];
                    }
                    c.particular=tridiagonal_variable(diagonal,lower,upper,std::move(c.particular));
                    c.left=tridiagonal_variable(diagonal,lower,upper,std::move(c.left));
                    c.right=tridiagonal_variable(diagonal,lower,upper,std::move(c.right));
                } else {
                    c.particular=tridiagonal(c.k,c.ell,std::move(c.particular));
                    c.left=tridiagonal(c.k,c.ell,std::move(c.left));c.right=tridiagonal(c.k,c.ell,std::move(c.right));
                }
                c.matrix={c.kfoot[1]-c.ellfoot[1]*c.left.front(),-c.ellfoot[1]*c.right.front(),
                          -c.ellfoot[last-1]*c.left.back(),c.kfoot[last-1]-c.ellfoot[last-1]*c.right.back()};
                c.rhs[0]-=c.ellfoot[1]*c.particular.front();c.rhs[1]-=c.ellfoot[last-1]*c.particular.back();
            }
        }
        admittance[impl_->endpoints[k][0]]+=c.kfoot[1];admittance[impl_->endpoints[k][1]]+=c.kfoot[last-1];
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
        // Reject trial states outside the EOS interval, including eliminated
        // interior pressures, so line search can recover without committing.
        if(net_.eos||net_.mixture_eos) {
            auto in_range=[&](double p) {return p>0&&std::isfinite(p)&&p>=(net_.mixture_eos?net_.mixture_eos->pressure_min():net_.eos->pressure_min())&&p<=(net_.mixture_eos?net_.mixture_eos->pressure_max():net_.eos->pressure_max());};
            for(std::size_t i=0;i<count;++i) if(!in_range(x[i])) return false;
            for(std::size_t k=0;k<blocks.size();++k) {
                const auto& c=blocks[k];const auto ids=impl_->endpoints[k];
                for(std::size_t j=0;j<c.particular.size();++j)
                    if(!in_range(c.particular[j]+c.left[j]*x[ids[0]]+c.right[j]*x[ids[1]])) return false;
            }
        }
        residual=Eigen::VectorXd::Zero(total);std::vector<Triplet> entries;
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
                const auto q=inverse(k,side==0?0:state_[k].pressure.size()-1,c.matrix[2*side]*x[ids[0]]+c.matrix[2*side+1]*x[ids[1]]+c.rhs[side],x[row],side==0?1:-1);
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
        if(jacobian) {jacobian->resize(total,total);jacobian->setFromTriplets(entries.begin(),entries.end());jacobian->makeCompressed();}
        return residual.allFinite();
    };
    Eigen::VectorXd x(total);for(std::size_t i=0;i<count;++i) x[i]=impl_->pressure[i];
    for(std::size_t k=0;k<compressors_.size();++k) x[count+k]=compressors_[k].mass_flow;
    bool solved=false;int iterations=0;
    for(;iterations<o.max_iterations;++iterations) {
        Eigen::VectorXd residual;Sparse jacobian;
        require(evaluate(x,residual,&jacobian),"non-finite endpoint residual");
        const double norm=residual.lpNorm<Eigen::Infinity>();
        if(norm<.05) {solved=true;break;}
        Eigen::SparseLU<Sparse> lu;lu.compute(jacobian);
        require(lu.info()==Eigen::Success,"endpoint Jacobian factorization failed");
        const Eigen::VectorXd change=lu.solve(-residual);
        require(lu.info()==Eigen::Success&&change.allFinite(),"endpoint linear solve failed");
        require((jacobian*change+residual).lpNorm<Eigen::Infinity>()<=1e-8*(1+norm),"endpoint linearized residual exceeds tolerance");
        bool accepted=false;double damping=1;
        for(int j=0;j<40;++j,damping*=.5) {
            Eigen::VectorXd trial=x+damping*change,r;
            if(evaluate(trial,r,nullptr)&&(r.lpNorm<Eigen::Infinity>()<norm*(1-1e-4*damping)||r.lpNorm<Eigen::Infinity>()<.05)) {
                x=std::move(trial);accepted=true;break;
            }
        }
        require(accepted,"endpoint line search failed; state was not advanced");
    }
    // A final evaluation permits the last allowed Newton update to converge.
    if(!solved) {Eigen::VectorXd r;solved=evaluate(x,r,nullptr)&&r.lpNorm<Eigen::Infinity>()<.05;}
    require(solved,"endpoint Newton iteration limit reached; state was not advanced");
    auto next=state_;
    double max_characteristic=0,max_flow=0,max_mach=0,correction=0,nonlinear_correction=0,foot_correction=0;
    for(std::size_t k=0;k<next.size();++k) {
        auto& s=next[k];const auto& c=blocks[k];const auto ids=impl_->endpoints[k];const auto last=s.pressure.size()-1;
        s.pressure.front()=x[ids[0]];s.pressure.back()=x[ids[1]];
        for(std::size_t j=1;j<last;++j) s.pressure[j]=c.particular[j-1]+c.left[j-1]*s.pressure.front()+c.right[j-1]*s.pressure.back();
        if(net_.eos||net_.mixture_eos) s.speed=0;
        if(net_.mixture_eos) s.y=composition.pipes[k].y;
        for(std::size_t j=0;j<=last;++j) {
            require(positive(s.pressure[j]),"nonpositive reconstructed absolute pressure; state was not advanced");
            double ml=0,mr=0;
            if(j>0) ml=inverse(k,j,c.plus[j]-c.kfoot[j-1]*s.pressure[j]+c.ellfoot[j-1]*s.pressure[j-1],s.pressure[j]).mass;
            if(j<last) mr=inverse(k,j,c.minus[j]+c.kfoot[j+1]*s.pressure[j]-c.ellfoot[j+1]*s.pressure[j+1],s.pressure[j]).mass;
            const double m=j==0?mr:(j==last?ml:.5*(ml+mr));
            require(std::isfinite(m),"non-finite reconstructed mass flow");s.mass_flow[j]=m;
            const double g=m+.5*dt*source(k,j,m,s.pressure[j]);
            if(j>0) max_characteristic=std::max(max_characteristic,std::abs(g-(c.plus[j]-c.kfoot[j-1]*s.pressure[j]+c.ellfoot[j-1]*s.pressure[j-1])));
            if(j<last) max_characteristic=std::max(max_characteristic,std::abs(g-(c.minus[j]+c.kfoot[j+1]*s.pressure[j]-c.ellfoot[j+1]*s.pressure[j+1])));
            max_flow=std::max(max_flow,std::abs(m));
            double mach=std::abs(m)*s.speed/(s.area*s.pressure[j]);
            if(net_.eos||net_.mixture_eos) {
                const auto e=material(k,j,s.pressure[j]);const double local_speed=std::sqrt(e.isothermal_speed_squared);
                s.speed=std::max(s.speed,local_speed);mach=std::abs(m)/(s.area*e.density*local_speed);
            }
            require(std::isfinite(mach)&&mach<=o.max_mach,"computed Mach number exceeds max_mach; state was not advanced");
            max_mach=std::max(max_mach,mach);
        }
        if(!o.explicit_moc) {
            const auto& old=state_[k];
            const double old_difference=source(k,last,old.mass_flow.back(),old.pressure.back())-source(k,0,old.mass_flow.front(),old.pressure.front());
            const double new_difference=source(k,last,s.mass_flow.back(),s.pressure.back())-source(k,0,s.mass_flow.front(),s.pressure.front());
            correction-=.25*dt*dt*(new_difference-old_difference);
            if(net_.eos||net_.mixture_eos) for(std::size_t j=0;j<last;++j) {
                const double chi0=material(k,j,old.pressure[j]).drho_dp,chi1=material(k,j+1,old.pressure[j+1]).drho_dp;
                const double dp0=s.pressure[j]-old.pressure[j],dp1=s.pressure[j+1]-old.pressure[j+1];
                nonlinear_correction+=.5*s.area*s.dx*((net_.mixture_eos?net_.mixture_eos->density_change(old.pressure[j],s.pressure[j],s.y[j]):net_.eos->density_change(old.pressure[j],s.pressure[j]))-chi0*dp0+
                    (net_.mixture_eos?net_.mixture_eos->density_change(old.pressure[j+1],s.pressure[j+1],s.y[j+1]):net_.eos->density_change(old.pressure[j+1],s.pressure[j+1]))-chi1*dp1);
                foot_correction+=.25*s.area*s.dx*(chi0-chi1)*(dp0-dp1);
            }
        }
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
    d.gas_mass=total_mass(next,impl_->b2,net_.eos.get(),net_.mixture_eos.get());
    d.boundary_mass_increment=.5*dt*(external_old+external_new);
    d.crossed_source_correction=correction;
    d.nonlinear_density_correction=nonlinear_correction;d.variable_foot_correction=foot_correction;
    d.physical_mass_residual=mass_change(state_,next,impl_->b2,net_.eos.get(),net_.mixture_eos.get())-d.boundary_mass_increment;
    d.has_prc_mass_identity=!o.explicit_moc;
    d.corrected_mass_residual=d.physical_mass_residual-correction-nonlinear_correction-foot_correction;
    d.max_abs_physical_mass_residual=std::max(d.max_abs_physical_mass_residual,std::abs(d.physical_mass_residual));
    d.max_abs_corrected_mass_residual=std::max(d.max_abs_corrected_mass_residual,std::abs(d.corrected_mass_residual));
    // Include summation/Schur roundoff and the bounded initial/endpoint tolerances.
    const double storage_tolerance=64*std::numeric_limits<double>::epsilon()*(d.gas_mass+diag_.gas_mass)+dt*final_tol*count;
    if(o.explicit_moc) require(positive(d.gas_mass)&&std::isfinite(d.physical_mass_residual),"non-finite MOC physical mass audit; state was not advanced");
    else require(positive(d.gas_mass)&&std::isfinite(d.corrected_mass_residual)&&std::abs(d.corrected_mass_residual)<=storage_tolerance,"crossed-source storage identity exceeds tolerance; state was not advanced");
    SpeciesDiagnostics species_next=species_;
    if(net_.mixture_eos) {
        species_next=composition.diagnostics;auto& h=species_next;
        h.hydrogen_mass=hydrogen_inventory(net_,next);h.base_mass=d.gas_mass-h.hydrogen_mass;
        for(std::size_t k=0;k<next.size();++k)for(std::size_t j=0;j<next[k].pressure.size();++j){
            const auto& s=next[k];double volume=s.area*s.dx*(j==0||j+1==s.pressure.size()?.5:1.);
            double reset=volume*net_.mixture_eos->evaluate(s.pressure[j],s.y[j]).density-composition.pipes[k].m_fv[j];
            h.mass_pressure_reset+=reset;h.h2_pressure_reset+=composition.pipes[k].w_fv[j]*reset;
        }
        double boundary_h2=.5*dt*(external_hydrogen_rate(net_,state_,compressors_,impl_->node_y,impl_->endpoints,impl_->compressor_endpoints,diag_.time)+external_hydrogen_rate(net_,next,next_compressors,composition.node_y,impl_->endpoints,impl_->compressor_endpoints,time));
        h.physical_h2_residual=h.hydrogen_mass-species_.hydrogen_mass-boundary_h2;
        h.mass_quadrature_difference=h.external_mass_integral-d.boundary_mass_increment;
        h.h2_quadrature_difference=h.external_h2_integral-boundary_h2;
        h.mass_identity_residual=d.physical_mass_residual-h.mass_pressure_reset-h.mass_quadrature_difference-h.junction_mass_imbalance-h.fv_mass_residual;
        h.h2_identity_residual=h.physical_h2_residual-h.h2_pressure_reset-h.h2_quadrature_difference-h.junction_h2_imbalance-h.fv_h2_residual;
        double bound=512*std::numeric_limits<double>::epsilon()*(1+d.gas_mass+diag_.gas_mass);
        require(std::isfinite(h.hydrogen_mass)&&std::abs(h.mass_identity_residual)<=bound&&std::abs(h.h2_identity_residual)<=bound,"species split balance identity exceeds tolerance; state was not advanced");
        h.cumulative_physical_h2_residual=species_.cumulative_physical_h2_residual+h.physical_h2_residual;
        h.cumulative_external_h2_integral=species_.cumulative_external_h2_integral+h.external_h2_integral;
        h.cumulative_h2_pressure_reset=species_.cumulative_h2_pressure_reset+h.h2_pressure_reset;
        h.cumulative_h2_quadrature_difference=species_.cumulative_h2_quadrature_difference+h.h2_quadrature_difference;
        h.cumulative_junction_h2_imbalance=species_.cumulative_junction_h2_imbalance+h.junction_h2_imbalance;
        h.cumulative_fv_h2_residual=species_.cumulative_fv_h2_residual+h.fv_h2_residual;
    }
    for(std::size_t i=0;i<count;++i) impl_->pressure[i]=x[i];
    if(net_.mixture_eos) {impl_->node_y=std::move(composition.node_y);species_=species_next;}
    state_=std::move(next);compressors_=std::move(next_compressors);diag_=d;
}
void Solver::step_shared(double dt) {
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
    CompositionCandidate composition;
    if(net_.mixture_eos) composition=transport_composition(net_,state_,compressors_,impl_->node_y,impl_->endpoints,impl_->compressor_endpoints,diag_.time,dt);
    auto material=[&](std::size_t k,std::size_t j,double p) {
        if(net_.mixture_eos)return net_.mixture_eos->evaluate(p,composition.pipes[k].y[j]);
        return net_.eos?net_.eos->evaluate(p):EosPoint{p/impl_->b2,1/impl_->b2,impl_->b2};
    };
    auto source_value=[&](std::size_t k,std::size_t j,double m,double pressure)->DarcySource {
        const auto& p=net_.pipes[k];
        if(!net_.eos&&!net_.mixture_eos&&p.friction_model==FrictionModel::Fixed) {
            const double coefficient=impl_->source_coefficient[k];
            const double value=coefficient*(m*std::abs(m)/pressure);
            return {value,2*coefficient*std::abs(m)/pressure,-value/pressure};
        }
        const auto e=material(k,j,pressure);double signed_fm2,derivative;
        if(p.friction_model==FrictionModel::Fixed) {
            signed_fm2=p.friction*m*std::abs(m);derivative=2*p.friction*std::abs(m);
        } else {
            const double reynolds_per_mass=p.diameter/(state_[k].area*p.dynamic_viscosity),re=std::abs(m)*reynolds_per_mass;
            if(re<=2300) {signed_fm2=64*m/reynolds_per_mass;derivative=64/reynolds_per_mass;}
            else {
                const auto f=colebrook(re,p.roughness/p.diameter);
                signed_fm2=f[0]*m*std::abs(m);derivative=std::abs(m)*(2*f[0]+f[1]*re);
            }
        }
        const double coefficient=1/(2*p.diameter*state_[k].area*p.efficiency*e.density),value=coefficient*signed_fm2;
        return {value,coefficient*derivative,-value*e.drho_dp/e.density};
    };
    auto source=[&](std::size_t k,std::size_t j,double m,double p) {
        double value=source_value(k,j,m,p).value;
        if(o.include_gravity) value+=impl_->gravity_coefficient[k]*material(k,j,p).density;
        require(std::isfinite(value),"non-finite momentum source");return value;
    };
    struct Flow {double mass,gm,gp;};
    auto inverse=[&](std::size_t k,std::size_t j,double rhs,double pressure,double direction=1)->Flow {
        require(std::isfinite(rhs)&&positive(pressure),"invalid characteristic inverse data");
        // Gravity is not odd in flow. Convert it to this port's orientation,
        // then invert only the monotone odd friction term at the new pressure.
        double gravity_gp=0;
        if(o.include_gravity) {
            const auto e=material(k,j,pressure);const double weight=.5*dt*direction*impl_->gravity_coefficient[k];
            rhs-=weight*e.density;gravity_gp=weight*e.drho_dp;
            require(std::isfinite(rhs)&&std::isfinite(gravity_gp),"non-finite gravity characteristic inverse");
        }
        const auto& p=net_.pipes[k];double m=0;
        if(p.friction_model==FrictionModel::Fixed) {
            const double r=(net_.eos||net_.mixture_eos)?.5*dt*p.friction/(2*p.diameter*state_[k].area*p.efficiency*material(k,j,pressure).density):.5*dt*impl_->source_coefficient[k]/pressure;
            const double disc=1+4*r*std::abs(rhs);
            require(std::isfinite(disc),"characteristic inverse exceeds floating-point range");
            m=rhs/(.5+.5*std::sqrt(disc));
            if(!net_.eos&&!net_.mixture_eos) return {m,1+2*r*std::abs(m),-r*m*std::abs(m)/pressure+gravity_gp};
        } else {
            double lo=0,hi=std::abs(rhs),magnitude=hi;
            bool converged=hi==0;
            for(int iter=0;iter<80&&!converged;++iter) {
                const auto src=source_value(k,j,magnitude,pressure);
                const double residual=magnitude+.5*dt*src.value-std::abs(rhs);
                if(std::abs(residual)<=4*std::numeric_limits<double>::epsilon()*(1+std::abs(rhs))) {converged=true;break;}
                if(residual>0) hi=magnitude;else lo=magnitude;
                const double candidate=magnitude-residual/(1+.5*dt*src.d_mass_flow);
                magnitude=candidate>lo&&candidate<hi?candidate:.5*(lo+hi);
            }
            require(converged,"Colebrook characteristic inverse did not converge");m=std::copysign(magnitude,rhs);
        }
        const auto src=source_value(k,j,m,pressure);
        require(std::isfinite(src.d_mass_flow)&&src.d_mass_flow>=0&&std::isfinite(src.d_pressure),"invalid source derivatives");
        return {m,1+.5*dt*src.d_mass_flow,.5*dt*src.d_pressure+gravity_gp};
    };
    struct Block {
        double k=0,ell=0;
        std::vector<double> kp,ep,km,em,chi,plus,minus,particular,left,right;
        std::array<double,4> matrix{};
        std::array<double,2> rhs{};
    };
    std::vector<Block> blocks(state_.size());
    auto property_guess=state_;
    auto next=state_;
    Eigen::VectorXd x(total);for(std::size_t i=0;i<count;++i) x[i]=impl_->pressure[i];
    for(std::size_t k=0;k<compressors_.size();++k) x[count+k]=compressors_[k].mass_flow;
    std::vector<std::vector<double>> old_chi(state_.size());
    for(std::size_t k=0;k<state_.size();++k) for(std::size_t j=0;j<state_[k].pressure.size();++j)
        old_chi[k].push_back(material(k,j,state_[k].pressure[j]).drho_dp);
    double max_cfl=0,max_characteristic=0,max_flow=0,max_mach=0,correction=0,nonlinear_correction=0,foot_correction=0;
    double property_relative=0,property_characteristic=0;
    int iterations=0,property_iterations=0,total_newton_iterations=0;
    bool property_solved=false;
    // Predictor-corrector is an explicit two-pass algorithm, independent of
    // the maximum iteration setting used by the converged Picard mode.
    const bool predictor_corrector=o.property_update==PropertyUpdate::SharedCellPredictorCorrector;
    const int property_limit=predictor_corrector?2:o.max_property_iterations;
    for(;property_iterations<property_limit;++property_iterations) {
    std::fill(admittance.begin(),admittance.end(),0.);
    max_cfl=max_characteristic=max_flow=max_mach=correction=nonlinear_correction=foot_correction=0;
    for(std::size_t k=0;k<state_.size();++k) {
        const auto& s=state_[k];auto& c=blocks[k];const auto last=s.pressure.size()-1;
        c.kp.assign(last+1,0);c.ep.assign(last+1,0);c.km.assign(last+1,0);c.em.assign(last+1,0);c.chi.resize(last);
        for(std::size_t j=0;j<last;++j) {
            double chi=.5*(old_chi[k][j]+old_chi[k][j+1]);
            if(o.property_update==PropertyUpdate::SharedCellMidpoint||(predictor_corrector&&property_iterations==1))
                chi=.25*(old_chi[k][j]+old_chi[k][j+1]+material(k,j,property_guess[k].pressure[j]).drho_dp+material(k,j+1,property_guess[k].pressure[j+1]).drho_dp);
            c.chi[j]=chi;
            const double ck=.5*s.area*(dt/s.dx+s.dx*chi/dt),ce=.5*s.area*(dt/s.dx-s.dx*chi/dt);
            require(std::isfinite(ck)&&ck>std::abs(ce),"unresolved shared-cell characteristic coefficient");
            c.kp[j+1]=c.km[j]=ck;c.ep[j+1]=c.em[j]=ce;
            max_cfl=std::max(max_cfl,dt/(s.dx*std::sqrt(chi)));
        }
        c.plus.resize(last+1);c.minus.resize(last+1);
        for(std::size_t j=1;j<=last;++j)
            c.plus[j]=c.kp[j]*s.pressure[j-1]-c.ep[j]*s.pressure[j]+s.mass_flow[j-1]-.5*dt*source(k,j-1,s.mass_flow[j-1],s.pressure[j-1]);
        for(std::size_t j=0;j<last;++j)
            c.minus[j]=-c.km[j]*s.pressure[j+1]+c.em[j]*s.pressure[j]+s.mass_flow[j+1]-.5*dt*source(k,j+1,s.mass_flow[j+1],s.pressure[j+1]);
        c.matrix={c.km[0],-c.em[0],-c.ep[last],c.kp[last]};c.rhs={c.minus[0],-c.plus[last]};
        if(last>1) {
            const auto size=last-1;
            c.particular.resize(size);c.left.assign(size,0);c.right.assign(size,0);
            for(std::size_t j=0;j<size;++j) c.particular[j]=c.plus[j+1]-c.minus[j+1];
            c.left.front()=c.ep[1];c.right.back()=c.em[last-1];
            std::vector<double> diagonal(size),lower(size),upper(size);
            for(std::size_t i=0;i<size;++i) {
                diagonal[i]=c.kp[i+1]+c.km[i+1];lower[i]=-c.ep[i+1];upper[i]=-c.em[i+1];
            }
            c.particular=tridiagonal_variable(diagonal,lower,upper,std::move(c.particular));
            c.left=tridiagonal_variable(diagonal,lower,upper,std::move(c.left));
            c.right=tridiagonal_variable(diagonal,lower,upper,std::move(c.right));
            c.matrix={c.km[0]-c.em[0]*c.left.front(),-c.em[0]*c.right.front(),
                      -c.ep[last]*c.left.back(),c.kp[last]-c.ep[last]*c.right.back()};
            c.rhs[0]-=c.em[0]*c.particular.front();c.rhs[1]-=c.ep[last]*c.particular.back();
        }
        admittance[impl_->endpoints[k][0]]+=c.km[0];admittance[impl_->endpoints[k][1]]+=c.kp[last];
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
        // Reject trial states outside the EOS interval, including eliminated
        // interior pressures, so line search can recover without committing.
        if(net_.eos||net_.mixture_eos) {
            auto in_range=[&](double p) {return p>0&&std::isfinite(p)&&p>=(net_.mixture_eos?net_.mixture_eos->pressure_min():net_.eos->pressure_min())&&p<=(net_.mixture_eos?net_.mixture_eos->pressure_max():net_.eos->pressure_max());};
            for(std::size_t i=0;i<count;++i) if(!in_range(x[i])) return false;
            for(std::size_t k=0;k<blocks.size();++k) {
                const auto& c=blocks[k];const auto ids=impl_->endpoints[k];
                for(std::size_t j=0;j<c.particular.size();++j)
                    if(!in_range(c.particular[j]+c.left[j]*x[ids[0]]+c.right[j]*x[ids[1]])) return false;
            }
        }
        residual=Eigen::VectorXd::Zero(total);std::vector<Triplet> entries;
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
                const auto q=inverse(k,side==0?0:state_[k].pressure.size()-1,c.matrix[2*side]*x[ids[0]]+c.matrix[2*side+1]*x[ids[1]]+c.rhs[side],x[row],side==0?1:-1);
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
        if(jacobian) {jacobian->resize(total,total);jacobian->setFromTriplets(entries.begin(),entries.end());jacobian->makeCompressed();}
        return residual.allFinite();
    };
    bool solved=false;iterations=0;
    for(;iterations<o.max_iterations;++iterations) {
        Eigen::VectorXd residual;Sparse jacobian;
        require(evaluate(x,residual,&jacobian),"non-finite endpoint residual");
        const double norm=residual.lpNorm<Eigen::Infinity>();
        if(norm<.05) {solved=true;break;}
        Eigen::SparseLU<Sparse> lu;lu.compute(jacobian);
        require(lu.info()==Eigen::Success,"endpoint Jacobian factorization failed");
        const Eigen::VectorXd change=lu.solve(-residual);
        require(lu.info()==Eigen::Success&&change.allFinite(),"endpoint linear solve failed");
        require((jacobian*change+residual).lpNorm<Eigen::Infinity>()<=1e-8*(1+norm),"endpoint linearized residual exceeds tolerance");
        bool accepted=false;double damping=1;
        for(int j=0;j<40;++j,damping*=.5) {
            Eigen::VectorXd trial=x+damping*change,r;
            if(evaluate(trial,r,nullptr)&&(r.lpNorm<Eigen::Infinity>()<norm*(1-1e-4*damping)||r.lpNorm<Eigen::Infinity>()<.05)) {
                x=std::move(trial);accepted=true;break;
            }
        }
        require(accepted,"endpoint line search failed; state was not advanced");
    }
    // A final evaluation permits the last allowed Newton update to converge.
    if(!solved) {Eigen::VectorXd r;solved=evaluate(x,r,nullptr)&&r.lpNorm<Eigen::Infinity>()<.05;}
    require(solved,"endpoint Newton iteration limit reached; state was not advanced");
    total_newton_iterations+=iterations;
    next=state_;
    for(std::size_t k=0;k<next.size();++k) {
        auto& s=next[k];const auto& c=blocks[k];const auto ids=impl_->endpoints[k];const auto last=s.pressure.size()-1;
        s.pressure.front()=x[ids[0]];s.pressure.back()=x[ids[1]];
        for(std::size_t j=1;j<last;++j) s.pressure[j]=c.particular[j-1]+c.left[j-1]*s.pressure.front()+c.right[j-1]*s.pressure.back();
        if(net_.eos||net_.mixture_eos) s.speed=0;
        if(net_.mixture_eos) s.y=composition.pipes[k].y;
        for(std::size_t j=0;j<=last;++j) {
            require(positive(s.pressure[j]),"nonpositive reconstructed absolute pressure; state was not advanced");
            double ml=0,mr=0;
            if(j>0) ml=inverse(k,j,c.plus[j]-c.kp[j]*s.pressure[j]+c.ep[j]*s.pressure[j-1],s.pressure[j]).mass;
            if(j<last) mr=inverse(k,j,c.minus[j]+c.km[j]*s.pressure[j]-c.em[j]*s.pressure[j+1],s.pressure[j]).mass;
            const double m=j==0?mr:(j==last?ml:.5*(ml+mr));
            require(std::isfinite(m),"non-finite reconstructed mass flow");s.mass_flow[j]=m;
            const double g=m+.5*dt*source(k,j,m,s.pressure[j]);
            if(j>0) max_characteristic=std::max(max_characteristic,std::abs(g-(c.plus[j]-c.kp[j]*s.pressure[j]+c.ep[j]*s.pressure[j-1])));
            if(j<last) max_characteristic=std::max(max_characteristic,std::abs(g-(c.minus[j]+c.km[j]*s.pressure[j]-c.em[j]*s.pressure[j+1])));
            max_flow=std::max(max_flow,std::abs(m));
            double mach=std::abs(m)*s.speed/(s.area*s.pressure[j]);
            if(net_.eos||net_.mixture_eos) {
                const auto e=material(k,j,s.pressure[j]);const double local_speed=std::sqrt(e.isothermal_speed_squared);
                s.speed=std::max(s.speed,local_speed);mach=std::abs(m)/(s.area*e.density*local_speed);
            }
            require(std::isfinite(mach)&&mach<=o.max_mach,"computed Mach number exceeds max_mach; state was not advanced");
            max_mach=std::max(max_mach,mach);
        }
        const auto& old=state_[k];
        const double old_difference=source(k,last,old.mass_flow.back(),old.pressure.back())-source(k,0,old.mass_flow.front(),old.pressure.front());
        const double new_difference=source(k,last,s.mass_flow.back(),s.pressure.back())-source(k,0,s.mass_flow.front(),s.pressure.front());
        correction-=.25*dt*dt*(new_difference-old_difference);
        if(net_.eos||net_.mixture_eos) for(std::size_t j=0;j<last;++j) {
            // For a shared cell susceptibility, the exact cell storage is A*dx*chi_c*Delta(mean p).
            // Therefore the whole physical-minus-discrete density increment is recorded here;
            // the former unequal-foot correction vanishes identically.
            const double chi0=c.chi[j],chi1=c.chi[j];
            const double dp0=s.pressure[j]-old.pressure[j],dp1=s.pressure[j+1]-old.pressure[j+1];
            nonlinear_correction+=.5*s.area*s.dx*((net_.mixture_eos?net_.mixture_eos->density_change(old.pressure[j],s.pressure[j],s.y[j]):net_.eos->density_change(old.pressure[j],s.pressure[j]))-chi0*dp0+
                (net_.mixture_eos?net_.mixture_eos->density_change(old.pressure[j+1],s.pressure[j+1],s.y[j+1]):net_.eos->density_change(old.pressure[j+1],s.pressure[j+1]))-chi1*dp1);
            foot_correction+=.25*s.area*s.dx*(chi0-chi1)*(dp0-dp1);
        }
    }
    property_relative=property_characteristic=0;
    if(o.property_update==PropertyUpdate::SharedCellMidpoint||predictor_corrector) {
        for(std::size_t k=0;k<state_.size();++k) {
            const auto& old=state_[k];const auto& ns=next[k];const auto& c=blocks[k];
            for(std::size_t j=0;j<c.chi.size();++j) {
                const double target=.25*(old_chi[k][j]+old_chi[k][j+1]+material(k,j,ns.pressure[j]).drho_dp+material(k,j+1,ns.pressure[j+1]).drho_dp);
                const double diff=target-c.chi[j];
                property_relative=std::max(property_relative,std::abs(diff)/target);
                const double dp=(ns.pressure[j]-old.pressure[j])+(ns.pressure[j+1]-old.pressure[j+1]);
                property_characteristic=std::max(property_characteristic,std::abs(.5*old.area*old.dx/dt*diff*dp));
            }
        }
    }
    if(predictor_corrector) {
        // Accept the corrector after exactly two pressure solves. Its material
        // consistency defect is diagnostic, not a Picard convergence gate.
        if(property_iterations==1) {property_solved=true;++property_iterations;break;}
    } else if(property_relative<=o.property_relative_tolerance&&property_characteristic<=.05*tolerance) {property_solved=true;++property_iterations;break;}
    property_guess=next;
    }
    require(property_solved,"shared-cell material fixed point did not converge; state was not advanced");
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
    d.last_property_iterations=property_iterations;
    d.max_property_iterations=std::max(d.max_property_iterations,property_iterations);
    d.total_property_iterations+=property_iterations;d.total_property_newton_iterations+=total_newton_iterations;
    d.property_relative_residual=property_relative;d.property_characteristic_residual=property_characteristic;
    d.max_property_relative_residual=std::max(d.max_property_relative_residual,property_relative);
    d.max_property_characteristic_residual=std::max(d.max_property_characteristic_residual,property_characteristic);
    d.max_cfl=std::max(d.max_cfl,max_cfl);d.max_mach=std::max(d.max_mach,max_mach);
    d.max_characteristic_residual=std::max(d.max_characteristic_residual,max_characteristic);
    d.max_endpoint_residual=std::max(d.max_endpoint_residual,endpoint);
    d.max_pressure_boundary_residual=std::max(d.max_pressure_boundary_residual,pressure_residual);
    d.max_compressor_pressure_residual=std::max(d.max_compressor_pressure_residual,compressor_pressure_residual);
    d.gas_mass=total_mass(next,impl_->b2,net_.eos.get(),net_.mixture_eos.get());
    d.boundary_mass_increment=.5*dt*(external_old+external_new);
    d.crossed_source_correction=correction;
    d.nonlinear_density_correction=nonlinear_correction;d.variable_foot_correction=foot_correction;
    d.physical_mass_residual=mass_change(state_,next,impl_->b2,net_.eos.get(),net_.mixture_eos.get())-d.boundary_mass_increment;
    d.corrected_mass_residual=d.physical_mass_residual-correction-nonlinear_correction-foot_correction;
    d.max_abs_physical_mass_residual=std::max(d.max_abs_physical_mass_residual,std::abs(d.physical_mass_residual));
    d.max_abs_corrected_mass_residual=std::max(d.max_abs_corrected_mass_residual,std::abs(d.corrected_mass_residual));
    // Include summation/Schur roundoff and the bounded initial/endpoint tolerances.
    const double storage_tolerance=64*std::numeric_limits<double>::epsilon()*(d.gas_mass+diag_.gas_mass)+dt*final_tol*count;
    require(positive(d.gas_mass)&&std::isfinite(d.corrected_mass_residual)&&std::abs(d.corrected_mass_residual)<=storage_tolerance,"crossed-source storage identity exceeds tolerance; state was not advanced");
    SpeciesDiagnostics species_next=species_;
    if(net_.mixture_eos) {
        species_next=composition.diagnostics;auto& h=species_next;
        h.hydrogen_mass=hydrogen_inventory(net_,next);h.base_mass=d.gas_mass-h.hydrogen_mass;
        for(std::size_t k=0;k<next.size();++k)for(std::size_t j=0;j<next[k].pressure.size();++j){
            const auto& s=next[k];double volume=s.area*s.dx*(j==0||j+1==s.pressure.size()?.5:1.);
            double reset=volume*net_.mixture_eos->evaluate(s.pressure[j],s.y[j]).density-composition.pipes[k].m_fv[j];
            h.mass_pressure_reset+=reset;h.h2_pressure_reset+=composition.pipes[k].w_fv[j]*reset;
        }
        double boundary_h2=.5*dt*(external_hydrogen_rate(net_,state_,compressors_,impl_->node_y,impl_->endpoints,impl_->compressor_endpoints,diag_.time)+external_hydrogen_rate(net_,next,next_compressors,composition.node_y,impl_->endpoints,impl_->compressor_endpoints,time));
        h.physical_h2_residual=h.hydrogen_mass-species_.hydrogen_mass-boundary_h2;
        h.mass_quadrature_difference=h.external_mass_integral-d.boundary_mass_increment;
        h.h2_quadrature_difference=h.external_h2_integral-boundary_h2;
        h.mass_identity_residual=d.physical_mass_residual-h.mass_pressure_reset-h.mass_quadrature_difference-h.junction_mass_imbalance-h.fv_mass_residual;
        h.h2_identity_residual=h.physical_h2_residual-h.h2_pressure_reset-h.h2_quadrature_difference-h.junction_h2_imbalance-h.fv_h2_residual;
        double bound=512*std::numeric_limits<double>::epsilon()*(1+d.gas_mass+diag_.gas_mass);
        require(std::isfinite(h.hydrogen_mass)&&std::abs(h.mass_identity_residual)<=bound&&std::abs(h.h2_identity_residual)<=bound,"species split balance identity exceeds tolerance; state was not advanced");
        h.cumulative_physical_h2_residual=species_.cumulative_physical_h2_residual+h.physical_h2_residual;
        h.cumulative_external_h2_integral=species_.cumulative_external_h2_integral+h.external_h2_integral;
        h.cumulative_h2_pressure_reset=species_.cumulative_h2_pressure_reset+h.h2_pressure_reset;
        h.cumulative_h2_quadrature_difference=species_.cumulative_h2_quadrature_difference+h.h2_quadrature_difference;
        h.cumulative_junction_h2_imbalance=species_.cumulative_junction_h2_imbalance+h.junction_h2_imbalance;
        h.cumulative_fv_h2_residual=species_.cumulative_fv_h2_residual+h.fv_h2_residual;
    }
    for(std::size_t i=0;i<count;++i) impl_->pressure[i]=x[i];
    if(net_.mixture_eos) {impl_->node_y=std::move(composition.node_y);species_=species_next;}
    state_=std::move(next);compressors_=std::move(next_compressors);diag_=d;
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
