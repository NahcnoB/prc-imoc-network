#include "v50/gas.hpp"
#include "v50/gas_mixture_properties.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
using namespace v50::gas;
Series fixed(double v,double tf){return {{0,tf+10},{v,v}};}
int main(int argc,char**argv){try{
 if(argc!=5)throw std::runtime_error("usage runner smooth|sharp level output_dir forward|reverse");
 std::string forcing=argv[1],out=argv[3],direction=argv[4];int level=std::stoi(argv[2]);
 double dx=25./std::pow(2.,level),dt=1./std::pow(2.,level),tf=320.;
 const double pi=std::acos(-1.),T=283.15,W=.017376,WH=.00201588,R=8.314462618,A=pi*.5*.5/4,y0=.05,b2=R*T/((1-y0)*W+y0*WH),f=.01,flow=20.;
 const double shortq=flow*std::sqrt(1.5)/(1+std::sqrt(1.5)),longq=flow-shortq;
 auto drop=[&](double L,double m){return f*b2*m*m*L/(.5*A*A);};
 std::array<double,6> ps2{};ps2[0]=36e12;ps2[1]=ps2[0]-drop(100,flow);ps2[2]=ps2[1]-drop(100,shortq);ps2[3]=ps2[1]-drop(150,longq);ps2[4]=ps2[2]-drop(100,shortq);ps2[5]=ps2[4]-drop(100,flow);
 Network n;n.options.dt=dt;n.options.duration=tf;n.options.molar_mass=W;n.options.gas_constant=R;n.options.temperature=T;n.options.absolute_tolerance=1e-10;n.options.relative_tolerance=1e-12;n.options.max_mach=.3;
 EosMetadata meta{"ideal binary NG-H2","analytic","R6.3 controlled diffusion diagnostic",T,W,"NG pseudocomponent and hydrogen"};
 n.mixture_eos=std::make_shared<const MixtureIsothermalEOS>(MixtureIsothermalEOS::ideal(meta,W,WH,R));
 Series supply;if(forcing=="sharp")supply={{0,20,20+1e-8,tf+10},{y0,y0,.25,.25}};
 else if(forcing=="rapid")supply={{0,20,22,tf+10},{y0,y0,.25,.25}};
 else if(forcing=="smooth"){for(int i=0;i<=int((tf+10)*8);++i){double t=i*.125,v=t<=10?y0:t>=70?.25:y0+.1*(1-std::cos(pi*(t-10)/60));supply.times.push_back(t);supply.values.push_back(v);}}
 else if(forcing=="constant")supply=fixed(y0,tf);else throw std::runtime_error("invalid forcing");
 const std::array<std::string,6> ids{"S","A","B","C","D","T"};
 for(int i=0;i<6;++i){Node node;node.id=ids[i];node.kind=i==0?Kind::Pressure:Kind::Demand;node.initial_pressure=std::sqrt(ps2[i]);node.boundary=fixed(i==0?6e6:i==5?flow:0,tf);node.initial_y=y0;node.supply_y=i==0?supply:fixed(y0,tf);n.nodes.push_back(node);}
 const std::array<std::array<int,2>,6> ends{{{0,1},{1,2},{1,3},{2,4},{3,4},{4,5}}};
 const std::array<double,6> lengths{100,100,150,100,150,100},flows{flow,shortq,longq,shortq,longq,flow};
 for(int k=0;k<6;++k){Pipe p;p.id="P"+std::to_string(k+1);bool rev=direction=="reverse"&&(k%2==1);p.start=ids[ends[k][rev?1:0]];p.end=ids[ends[k][rev?0:1]];p.length=lengths[k];p.diameter=.5;p.friction=f;p.reaches=std::lround(lengths[k]/dx);p.initial_mass_flow=rev?-flows[k]:flows[k];
  for(int j=0;j<=p.reaches;++j){double z=double(j)/p.reaches;if(rev)z=1-z;p.initial_pressures.push_back(std::sqrt((1-z)*ps2[ends[k][0]]+z*ps2[ends[k][1]]));p.initial_y.push_back(y0);}n.pipes.push_back(p);}
 std::filesystem::create_directories(out);std::ofstream field(out+"/fields.csv"),hist(out+"/history.csv"),prof(out+"/profiles.csv");field<<std::setprecision(17);hist<<std::setprecision(17);prof<<std::setprecision(17);
 field<<"t,pipe,x,p,M,y,weight\n";hist<<"t,H2,gas_mass,p_T,M_S,y_T,fv_mass_residual,fv_h2_residual,physical_h2_residual,cumulative_physical_h2_residual\n";prof<<"t,pipe,x,p,M,y\n";
 Solver solver(n);double maxfv=0,maxfvh=0,maxidentity=0,maxmassid=0,maxphys=0,maxcfl=0,maxadv=0,maxout=0,minmass=1e100,miny=1,maxy=0,maxchar=0,maxjunc=0;
 auto output=[&](double t){for(int k=0;k<6;++k){const auto&s=solver.state()[k];bool rev=direction=="reverse"&&(k%2==1);int stride=1<<level;for(int j=0;j<int(s.y.size());j+=stride){double x=rev?lengths[k]-j*s.dx:j*s.dx;field<<t<<','<<k<<','<<x<<','<<s.pressure[j]<<','<<(rev?-1:1)*s.mass_flow[j]<<','<<s.y[j]<<','<<25*A*(j==0||j+1==int(s.y.size())?.5:1.)<<'\n';}
   if(std::fmod(t,40.)<1e-9)for(int j=0;j<int(s.y.size());++j)prof<<t<<','<<k<<','<<(rev?lengths[k]-j*s.dx:j*s.dx)<<','<<s.pressure[j]<<','<<(rev?-1:1)*s.mass_flow[j]<<','<<s.y[j]<<'\n';}
  const auto&d=solver.species_diagnostics();hist<<t<<','<<d.hydrogen_mass<<','<<solver.diagnostics().gas_mass<<','<<solver.node_pressures()[5]<<','<<solver.state()[0].mass_flow.front()<<','<<solver.node_mole_fractions()[5]<<','<<d.fv_mass_residual<<','<<d.fv_h2_residual<<','<<d.physical_h2_residual<<','<<d.cumulative_physical_h2_residual<<'\n';};
 output(0);const auto begin=std::chrono::steady_clock::now();const int steps=std::lround(tf/dt),stride=1<<level;
 for(int i=1;i<=steps;++i){solver.step(dt);auto d=solver.species_diagnostics();auto h=solver.diagnostics();maxfv=std::max(maxfv,std::abs(d.fv_mass_residual));maxfvh=std::max(maxfvh,std::abs(d.fv_h2_residual));maxidentity=std::max(maxidentity,std::abs(d.h2_identity_residual));maxmassid=std::max(maxmassid,std::abs(d.mass_identity_residual));maxphys=std::max(maxphys,std::abs(d.physical_h2_residual));maxcfl=std::max(maxcfl,h.max_cfl);maxadv=std::max(maxadv,d.max_advective_cfl);maxout=std::max(maxout,d.max_outflow_cfl);minmass=std::min(minmass,d.min_cell_mass);maxchar=std::max(maxchar,h.max_characteristic_residual);maxjunc=std::max(maxjunc,std::abs(d.junction_h2_imbalance));for(auto&s:solver.state())for(double y:s.y){miny=std::min(miny,y);maxy=std::max(maxy,y);}if(i%stride==0)output(i*dt);}
 const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();auto d=solver.species_diagnostics();std::ofstream sum(out+"/summary.csv");sum<<std::setprecision(17)<<"level,dx,dt,steps,wall_s,max_CFL,max_advective_CFL,max_outflow_CFL,min_mass,min_y,max_y,max_fv_mass,max_fv_H2,max_identity_H2,max_identity_mass,max_physical_H2,max_junction_H2,cumulative_physical_H2,cumulative_pressure_reset_H2,cumulative_quadrature_H2,final_H2,max_characteristic_residual\n"<<level<<','<<dx<<','<<dt<<','<<steps<<','<<elapsed<<','<<maxcfl<<','<<maxadv<<','<<maxout<<','<<minmass<<','<<miny<<','<<maxy<<','<<maxfv<<','<<maxfvh<<','<<maxidentity<<','<<maxmassid<<','<<maxphys<<','<<maxjunc<<','<<d.cumulative_physical_h2_residual<<','<<d.cumulative_h2_pressure_reset<<','<<d.cumulative_h2_quadrature_difference<<','<<d.hydrogen_mass<<','<<maxchar<<'\n';std::cout<<forcing<<" L"<<level<<' '<<elapsed<<"s maxfv="<<maxfvh<<" H2="<<d.hydrogen_mass<<'\n';
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
