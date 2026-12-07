#include "v50/gas_initial.hpp"
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

using namespace v50::gas;
namespace {
int checks=0;
void check(bool yes,const char* message){++checks;if(!yes)throw std::runtime_error(message);}
Network make(int cells=4,bool discrete=false,bool continuum=false) {
    Network n;n.options.dt=.1;n.options.duration=1;n.options.reaches=cells;
    n.options.include_gravity=discrete||continuum;
    n.nodes={{"a\"\n",Kind::Pressure,5e6,{{0,1},{5e6,5e6}}},{"b",Kind::Pressure,5e6,{{0,1},{5e6,5e6}}}};
    n.nodes[1].elevation=200;
    Pipe p;p.id="p\"\n";p.start=n.nodes[0].id;p.end="b";p.length=1000;p.diameter=.5;
    p.initial_pressures.assign(cells+1,5e6);
    if(discrete||continuum) {
        const double b2=n.options.gas_constant*n.options.temperature/n.options.molar_mass;
        const double q=n.options.gravity*200/(cells*b2);
        for(int j=1;j<=cells;++j)p.initial_pressures[j]=continuum?5e6*std::exp(-q*j):p.initial_pressures[j-1]*(1-q/2)/(1+q/2);
        n.nodes[1].initial_pressure=p.initial_pressures.back();
        n.nodes[1].boundary.values.assign(2,p.initial_pressures.back());
    }
    n.pipes={p};return n;
}
}
int main() {
    const auto path=std::filesystem::temp_directory_path()/("v50-initial-audit-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".json");
    try {
        Solver flat(make());const auto before=flat.state();auto audit=audit_initial_state(flat);
        check(audit.max_discrete_momentum_residual_pa==0,"flat rest residual");
        check(audit.inventory_kg>0,"inventory present");
        check(audit.max_junction_mass_residual_kg_s==0&&audit.max_pressure_boundary_residual_pa==0,"boundary residuals");
        check(flat.state()[0].pressure==before[0].pressure&&flat.state()[0].mass_flow==before[0].mass_flow&&flat.diagnostics().steps==0,"audit does not change state");
        auto n=make();n.pipes[0].initial_mass_flow=2;n.pipes[0].friction=.02;
        Solver flowing(n);audit=audit_initial_state(flowing);
        const double b2=n.options.gas_constant*n.options.temperature/n.options.molar_mass,rho=5e6/b2;
        const auto& s=flowing.state()[0];
        const double expected=s.dx*.02*4/(2*.5*s.area*s.area*rho);
        check(std::abs(audit.max_discrete_momentum_residual_pa-expected)<1e-10,"independent uniform-pressure friction imbalance");
        check(audit.pipes[0].max_mass_flow_difference_kg_s==0,"uniform initial flow");
        Solver rest(make(8,true));audit=audit_initial_state(rest);
        check(audit.max_discrete_momentum_residual_pa<2e-9,"discrete hydrostatic residual");
        Solver analytic4(make(4,false,true)),analytic8(make(8,false,true));
        const double r4=audit_initial_state(analytic4).max_discrete_momentum_residual_pa,r8=audit_initial_state(analytic8).max_discrete_momentum_residual_pa;
        check(r4>1e-4&&r4/r8>7.5&&r4/r8<8.5,"continuum profile local residual scales cubically with cell length");
        write_initial_audit(audit,path);std::ifstream f(path);std::string text((std::istreambuf_iterator<char>(f)),{});
        check(text.find("\"state_modified\": false")!=text.npos&&text.find("p\\\"\\u000a")!=text.npos,"JSON provenance and escaped identifier");
        flat.step(.1);bool rejected=false;try{audit_initial_state(flat);}catch(const std::invalid_argument&){rejected=true;}
        check(rejected,"initial audit rejects advanced state");
        std::filesystem::remove(path);std::cout<<"Gas initial audit: "<<checks<<" checks passed\n";return 0;
    } catch(const std::exception& e) {
        std::filesystem::remove(path);std::cerr<<"Gas initial audit: "<<e.what()<<'\n';return 1;
    }
}
