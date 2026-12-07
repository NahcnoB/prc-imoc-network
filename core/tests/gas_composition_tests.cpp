#include "v50/gas_composition.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace v50::gas;
namespace {
int checks=0;
void check(bool x,const char* m){++checks;if(!x)throw std::runtime_error(m);}
void near(double x,double y,double tol,const char* m){check(std::isfinite(x)&&std::abs(x-y)<=tol,m);}
template<class F>void reject(F f,const char* m){bool caught=false;try{f();}catch(const std::exception&){caught=true;}check(caught,m);}
Series constant(double a){return {{0,100},{a,a}};}
Network network(){Network n;n.options.dt=1;n.options.duration=20;n.options.molar_mass=.017376;n.options.gas_constant=8.314462618;n.options.temperature=283.15;n.options.absolute_tolerance=1e-10;n.options.relative_tolerance=1e-12;
 EosMetadata m{"binary","analytic","test exact ideal binary",n.options.temperature,n.options.molar_mass,"NG-H2"};n.mixture_eos=std::make_shared<const MixtureIsothermalEOS>(MixtureIsothermalEOS::ideal(m,n.options.molar_mass,.00201588,n.options.gas_constant));
 Node a{"A",Kind::Pressure,6e6,constant(6e6)},b{"B",Kind::Demand,6e6,constant(20)};a.supply_y={{0,10,100},{0,.2,.2}};b.supply_y=constant(0);n.nodes={a,b};Pipe p;p.id="P";p.start="A";p.end="B";p.length=1000;p.diameter=.5;p.reaches=40;p.initial_mass_flow=20;p.initial_y.assign(41,0);n.pipes={p};return n;}
}
int main(){try{
 auto n=network();const auto& e=*n.mixture_eos;
 for(double y:{0.,.2,.5,1.})near(e.mole_fraction(e.mass_fraction(y)),y,2e-16,"fraction roundtrip");
 reject([&]{e.mass_fraction(-1e-5);},"negative y rejection");reject([&]{e.mole_fraction(std::nan(""));},"NaN w rejection");
 near(e.evaluate(6e6,.2).density,6e6*((1-.2)*.017376+.2*.00201588)/(8.314462618*283.15),1e-14,"binary density");
 EosMetadata metadata{"synthetic","analytic","nonlinear density test",283.15,.017376,"binary"};
 auto tab=MixtureIsothermalEOS::tabulated(metadata,.017376,.00201588,{.1,.3},{1e6,2e6,4e6},{{10,21,48},{8,17,40}});
 auto lo=tab.evaluate(2.5e6,.1),hi=tab.evaluate(2.5e6,.3),mid=tab.evaluate(2.5e6,.2);near(mid.density,.5*(lo.density+hi.density),1e-14,"linear y density");near(mid.drho_dp,.5*(lo.drho_dp+hi.drho_dp),1e-20,"linear y chi");near(mid.isothermal_speed_squared,1/mid.drho_dp,0,"sound speed from own derivative");
 reject([&]{tab.evaluate(2e6,0);},"y extrapolation rejected");reject([&]{tab.evaluate(5e6,.2);},"p extrapolation rejected");
 // Direct frozen-flow probes reproduce the previously unsafe K11 states.
 State p;p.id="P";p.area=1;p.dx=1;p.pressure.assign(3,8.314462618*283.15/.017376);p.mass_flow={-1,0,1};p.y={.1,.2,.3};
 reject([&]{transport_composition(n,{p},{},{0,0},{{0,1}},{},0,2.5);},"depleting divergent flow rejected");
 p.y.assign(3,0);p.pressure={.1*8.314462618*283.15/.017376,100*8.314462618*283.15/.017376,.1*8.314462618*283.15/.017376};p.mass_flow={0,100,0};
 reject([&]{transport_composition(n,{p},{},{0,0},{{0,1}},{},0,.01);},"density-contrast depletion rejected");
 // Forward/reverse subcycling at steep pure-species fronts, no clipping.
 n.nodes[0].supply_y=constant(1);n.nodes[1].kind=Kind::Pressure;n.nodes[1].supply_y=constant(0);
 for(double sign:{-1.,1.}){p.pressure.assign(5,6e6);p.y={0,0,1,1,1};p.mass_flow.assign(5,sign*20);p.dx=1;p.area=.2;
  auto r=transport_composition(n,{p},{},{0,0},{{0,1}},{},0,1);check(r.diagnostics.substeps>1,"transport subcycled");check(r.diagnostics.max_outflow_cfl<=.900000000000001,"outflow CFL bounded");
  near(r.diagnostics.fv_mass_residual,0,1e-11,"total FV telescoping");near(r.diagnostics.fv_h2_residual,0,1e-11,"species FV telescoping");for(double y:r.pipes[0].y)check(y>=0&&y<=1,"unclipped bounded y");}
 // Coupled original PRC pressure algorithm and split diagnostics.
 n=network();Solver solver(n);for(int i=0;i<20;++i){solver.step(1);const auto& d=solver.species_diagnostics();near(d.h2_identity_residual,0,1e-9,"coupled species decomposition");near(d.mass_identity_residual,0,1e-8,"coupled mass decomposition");}
 check(solver.species_diagnostics().hydrogen_mass>0,"coupled H2 enters");
 const auto accepted=solver.state();const auto node_y=solver.node_mole_fractions();const auto d=solver.diagnostics();const auto h=solver.species_diagnostics();
 reject([&]{solver.step(100);},"out-of-range boundary rollback");check(solver.diagnostics().time==d.time&&solver.species_diagnostics().hydrogen_mass==h.hydrogen_mass,"diagnostics rollback");check(solver.state()[0].y==accepted[0].y&&solver.state()[0].pressure==accepted[0].pressure&&solver.node_mole_fractions()==node_y,"composition and pressure rollback");
 // Failure after a nonzero staged composition update must roll back all fields.
 for(bool table_failure:{false,true}){
  auto bad=network();bad.nodes[0].supply_y=constant(.2);bad.nodes[1].boundary={{0,1,100},{20,table_failure?500.:100.,table_failure?500.:100.}};
  if(table_failure){std::vector<double> pp{5.95e6,6.05e6};std::vector<std::vector<double>> rr;
   for(double y:{0.,.2}){std::vector<double> plane;for(double pressure:pp)plane.push_back(bad.mixture_eos->evaluate(pressure,y).density);rr.push_back(plane);}
   bad.mixture_eos=std::make_shared<const MixtureIsothermalEOS>(MixtureIsothermalEOS::tabulated(metadata,.017376,.00201588,{0,.2},pp,rr));bad.options.max_mach=1;
  }else bad.options.max_mach=.007;
  Solver guarded(bad);auto before=guarded.state();auto before_y=guarded.node_mole_fractions();auto before_h=guarded.species_diagnostics();
  reject([&]{guarded.step(1);},table_failure?"EOS-range failure after transport":"Mach failure after transport");
  check(guarded.state()[0].pressure==before[0].pressure&&guarded.state()[0].mass_flow==before[0].mass_flow&&guarded.state()[0].y==before[0].y,"staged hydraulic/species rollback");
  check(guarded.node_mole_fractions()==before_y&&guarded.diagnostics().time==0&&guarded.diagnostics().steps==0,"node/time rollback");
  check(guarded.species_diagnostics().hydrogen_mass==before_h.hydrogen_mass&&guarded.species_diagnostics().cumulative_external_h2_integral==0,"species history rollback");
 }
 std::cout<<"gas composition checks passed: "<<checks<<'\n';return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
