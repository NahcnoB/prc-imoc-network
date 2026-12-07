#include "v50/gas.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace v50::gas;
Network make(const std::filesystem::path& table,const std::string& fluid,double dt,double end,double m0,double pulse,PropertyUpdate mode) {
 Network n;n.options.temperature=283.15;n.options.molar_mass=fluid=="ng"?.017427296738:.00201588;
 n.options.dt=dt;n.options.duration=end;n.options.max_mach=.5;n.options.absolute_tolerance=1e-10;n.options.relative_tolerance=1e-12;n.options.include_gravity=false;n.options.property_update=mode;
 std::ifstream file(table);std::string line;std::getline(file,line);std::vector<double> pp,rr;
 while(std::getline(file,line)){std::replace(line.begin(),line.end(),',',' ');std::istringstream s(line);double p,r;if(s>>p>>r){pp.push_back(p);rr.push_back(r);}}
 n.eos=std::make_shared<IsothermalEOS>(IsothermalEOS::tabulated({fluid,"audit",table.string(),283.15,n.options.molar_mass,"fixed"},pp,rr));
 for(int k=0;k<2;++k){Node v;v.id=k?"right":"left";v.kind=Kind::Pressure;v.initial_pressure=5e6;v.boundary.times={0,dt,2*end+dt};v.boundary.values={5e6,5e6+(k?0:pulse),5e6+(k?0:pulse)};n.nodes.push_back(v);}
 Pipe p;p.id="P0";p.start="left";p.end="right";p.length=1000;p.diameter=.5;p.friction=.01;p.friction_model=FrictionModel::Fixed;p.efficiency=1;p.reaches=10;p.initial_mass_flow=m0;p.initial_pressures.assign(11,5e6);n.pipes.push_back(p);return n;
}
int main(int argc,char**argv){try{
 const std::filesystem::path inputs=argv[1],out=argv[2];std::filesystem::create_directories(out);
 std::ofstream sample(out/"source_sampling_fields.csv"),decay(out/"uniform_decay.csv"),rest(out/"rest.csv");
 sample<<std::setprecision(17)<<"fluid,cfl,initial_M,dt_s,index,dx_m,area_m2,diameter_m,friction,old_p,old_M,predictor_p,predictor_M,new_p,new_M\n";
 decay<<std::setprecision(17)<<"fluid,sign,steps,dt_s,final_time_s,initial_M,final_M,exact_M,max_pressure_drift_Pa,spatial_M_spread\n";
 rest<<std::setprecision(17)<<"fluid,mode,steps,max_pressure_drift_Pa,max_abs_M\n";
 for(std::string fluid:{"ng","h2"}){
  const auto table=inputs/(fluid+"_eos.csv");auto dummy=make(table,fluid,.01,1,0,0,PropertyUpdate::SharedCellPredictorCorrector);
  const double c0=std::sqrt(dummy.eos->evaluate(5e6).isothermal_speed_squared),rho=dummy.eos->evaluate(5e6).density;
  for(int sign:{1,-1})for(double cfl:{.5,1.,2.,4.}){
   const double dt=cfl*100/c0,m0=sign*(fluid=="ng"?100.:20.);
   auto np=make(table,fluid,dt,dt,m0,1e5,PropertyUpdate::SharedCellOld);auto nc=np;nc.options.property_update=PropertyUpdate::SharedCellPredictorCorrector;
   Solver predictor(np),pc(nc);predictor.step(dt);pc.step(dt);
   const auto& p=predictor.state()[0];const auto& s=pc.state()[0];
   for(std::size_t j=0;j<s.pressure.size();++j)sample<<fluid<<','<<cfl<<','<<m0<<','<<dt<<','<<j<<','<<s.dx<<','<<s.area<<",0.5,0.01,5000000,"<<m0<<','<<p.pressure[j]<<','<<p.mass_flow[j]<<','<<s.pressure[j]<<','<<s.mass_flow[j]<<'\n';
  }
  for(int sign:{1,-1})for(int steps:{4,8,16,32,64}){
   const double dt=1./steps,m0=sign*(fluid=="ng"?100.:20.);auto n=make(table,fluid,dt,1,m0,0,PropertyUpdate::SharedCellPredictorCorrector);Solver s(n);
   double pd=0;for(int i=0;i<steps;++i){s.step(dt);for(double p:s.state()[0].pressure)pd=std::max(pd,std::abs(p-5e6));}
   const auto& u=s.state()[0];const double coeff=.01/(2*.5*u.area*rho),exact=m0/(1+coeff*std::abs(m0));const auto mm=std::minmax_element(u.mass_flow.begin(),u.mass_flow.end());
   decay<<fluid<<','<<sign<<','<<steps<<','<<dt<<",1,"<<m0<<','<<u.mass_flow[5]<<','<<exact<<','<<pd<<','<<*mm.second-*mm.first<<'\n';
  }
  for(std::string mode:{"pc","prc"}){
   const double dt=4*100/c0;auto n=make(table,fluid,dt,10*dt,0,0,mode=="pc"?PropertyUpdate::SharedCellPredictorCorrector:PropertyUpdate::FrozenFoot);Solver s(n);double pd=0,mm=0;
   for(int i=0;i<10;++i){s.step(dt);for(double p:s.state()[0].pressure)pd=std::max(pd,std::abs(p-5e6));for(double m:s.state()[0].mass_flow)mm=std::max(mm,std::abs(m));}
   rest<<fluid<<','<<mode<<",10,"<<pd<<','<<mm<<'\n';
  }
 }
 std::cout<<"Audit probes complete: "<<out<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
