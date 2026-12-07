#include "v50/gas_initial.hpp"
#include "v50/physics.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>

namespace v50::gas {
namespace {
std::string quoted(const std::string& s) {
    std::ostringstream out;out<<'"';
    for(unsigned char c:s) {
        if(c=='"'||c=='\\')out<<'\\'<<c;
        else if(c<32)out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;
        else out<<c;
    }
    return out.str()+'"';
}
}
InitialStateAudit audit_initial_state(const Solver& solver) {
    if(solver.diagnostics().steps!=0||solver.diagnostics().time!=0)
        throw std::invalid_argument("initial audit requires an unadvanced solver");
    const auto& net=solver.network();const auto& o=net.options;
    const double b2=o.gas_constant*o.temperature/o.molar_mass;
    std::map<std::string,std::size_t> ids;
    std::vector<double> balance(net.nodes.size(),0);
    InitialStateAudit result;result.inventory_kg=solver.diagnostics().gas_mass;
    for(std::size_t j=0;j<net.nodes.size();++j) {
        const auto& n=net.nodes[j];ids.emplace(n.id,j);
        if(n.kind==Kind::Demand)balance[j]=n.boundary.at(0);
        else result.max_pressure_boundary_residual_pa=std::max(result.max_pressure_boundary_residual_pa,
            std::abs(solver.node_pressures()[j]-n.boundary.at(0)));
    }
    for(std::size_t k=0;k<net.pipes.size();++k) {
        const auto& p=net.pipes[k];const auto& s=solver.state()[k];
        const auto a=ids.at(p.start),b=ids.at(p.end);
        balance[a]+=s.mass_flow.front();balance[b]-=s.mass_flow.back();
        const double slope=o.include_gravity?(net.nodes[b].elevation-net.nodes[a].elevation)/p.length:0;
        auto source=[&](std::size_t j,double pressure,double m) {
            const double rho=net.mixture_eos?net.mixture_eos->evaluate(pressure,s.y[j]).density:net.eos?net.eos->evaluate(pressure).density:pressure/b2;
            double fm2=p.friction*m*std::abs(m);
            if(p.friction_model==FrictionModel::Colebrook) {
                const double factor=p.diameter/(s.area*p.dynamic_viscosity),re=std::abs(m)*factor;
                // Independently evaluate the declared steady Darcy law with
                // the existing water helper, including its analytic rest limit.
                fm2=re<=2300?64*m/factor:darcy_factor(re,p.roughness/p.diameter)*m*std::abs(m);
            }
            double value=fm2/(2*p.diameter*s.area*p.efficiency*rho);
            if(o.include_gravity)value+=rho*o.gravity*s.area*slope;
            if(!std::isfinite(value))throw std::runtime_error("non-finite initial source audit");
            return value;
        };
        InitialPipeAudit row;row.id=p.id;row.cells=s.pressure.size()-1;long double square=0;
        for(std::size_t j=1;j<s.pressure.size();++j) {
            const double residual=s.pressure[j]-s.pressure[j-1]+s.dx/(2*s.area)*
                (source(j,s.pressure[j],s.mass_flow[j])+source(j-1,s.pressure[j-1],s.mass_flow[j-1]));
            if(!std::isfinite(residual))throw std::runtime_error("non-finite initial momentum residual");
            row.max_discrete_momentum_residual_pa=std::max(row.max_discrete_momentum_residual_pa,std::abs(residual));
            square+=static_cast<long double>(residual)*residual;
            row.max_mass_flow_difference_kg_s=std::max(row.max_mass_flow_difference_kg_s,std::abs(s.mass_flow[j]-s.mass_flow[j-1]));
        }
        row.rms_discrete_momentum_residual_pa=std::sqrt(static_cast<double>(square/row.cells));
        result.max_discrete_momentum_residual_pa=std::max(result.max_discrete_momentum_residual_pa,row.max_discrete_momentum_residual_pa);
        result.pipes.push_back(row);
    }
    for(std::size_t k=0;k<net.compressors.size();++k) {
        const auto& c=net.compressors[k];const auto& s=solver.compressor_state()[k];
        balance[ids.at(c.start)]+=s.mass_flow;balance[ids.at(c.end)]-=s.mass_flow;
        result.max_compressor_pressure_residual_pa=std::max(result.max_compressor_pressure_residual_pa,
            std::abs(s.outlet_pressure-s.ratio*s.inlet_pressure));
    }
    for(std::size_t j=0;j<net.nodes.size();++j)if(net.nodes[j].kind==Kind::Demand)
        result.max_junction_mass_residual_kg_s=std::max(result.max_junction_mass_residual_kg_s,std::abs(balance[j]));
    return result;
}
void write_initial_audit(const InitialStateAudit& a,const std::filesystem::path& path) {
    std::ofstream f(path);f<<std::setprecision(17)
        <<"{\n  \"schema_version\": \"v50.initial_state_audit/1\",\n  \"state_modified\": false,"
        <<"\n  \"note\": \"Read-only initial-state audit, not a steady solve. Discrete cell residual is dp + dx*(S_left+S_right)/(2A), with signed friction plus enabled gravity. Continuum steady profiles can have nonzero residual.\","
        <<"\n  \"max_discrete_momentum_residual_pa\": "<<a.max_discrete_momentum_residual_pa
        <<",\n  \"max_junction_mass_residual_kg_s\": "<<a.max_junction_mass_residual_kg_s
        <<",\n  \"max_pressure_boundary_residual_pa\": "<<a.max_pressure_boundary_residual_pa
        <<",\n  \"max_compressor_pressure_residual_pa\": "<<a.max_compressor_pressure_residual_pa
        <<",\n  \"inventory_kg\": "<<a.inventory_kg<<",\n  \"pipes\": [";
    for(std::size_t i=0;i<a.pipes.size();++i) {
        const auto& p=a.pipes[i];if(i)f<<',';
        f<<"\n    {\"pipe_id\": "<<quoted(p.id)<<", \"cells\": "<<p.cells
          <<", \"max_discrete_momentum_residual_pa\": "<<p.max_discrete_momentum_residual_pa
          <<", \"rms_discrete_momentum_residual_pa\": "<<p.rms_discrete_momentum_residual_pa
          <<", \"max_mass_flow_difference_kg_s\": "<<p.max_mass_flow_difference_kg_s<<'}';
    }
    f<<"\n  ]\n}\n";f.flush();
    if(!f)throw std::runtime_error("cannot write initial-state audit: "+path.string());
}
}
