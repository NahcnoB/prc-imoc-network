// Matched linear standing waves in the production water and ideal-gas PRC solvers.
// This controlled numerical experiment is not field or thermal-model validation.
#include "v50/prc.hpp"
#include "v50/gas.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
int main(int argc,char**argv){
 if(argc!=2)return 2;std::ofstream f(argv[1]);if(!f)return 3;
 f<<std::setprecision(17)<<"fluid,cfl,n,time_over_transit,time_s,x_over_length,normalized_pressure,normalized_velocity,exact_pressure,exact_velocity\n";
 constexpr double L=1000,D=.5,p0=5e6,amp=1000,rhoW=998,g=9.81,pi=3.14159265358979323846;
 const int n=64;
 for(const std::string fluid:{"water","natural_gas","hydrogen"})for(double c:{1.,2.,4.,8.}){
  const bool water=fluid=="water";const double molar=fluid=="hydrogen"?.00201588:.017376;
  const double a=water?1000:std::sqrt(8.314*288.706/molar),dt=c*L/(a*n),area=pi*D*D/4;
  const int steps=int(5.25*n/c);
  if(water){
   v50::Network net;net.options.reaches=1;net.options.dt=dt;net.options.duration=steps*dt;
   net.options.friction=v50::Friction::Fixed;net.options.cavitation=v50::Cavitation::None;
   for(int i=0;i<n;i++){
    v50::Node node;node.id=i+1;node.starts={i+1};node.ends={(i+n-1)%n+1};net.nodes.push_back(node);
    v50::Pipe p;p.id=i+1;p.start_node=i+1;p.end_node=(i+1)%n+1;p.length=L/n;p.diameter=D;p.wave_speed=a;p.friction_flag=0;p.reaches=1;
    p.initial_head_start=(p0+amp*std::cos(2*pi*i/n))/(rhoW*g);p.initial_head_end=(p0+amp*std::cos(2*pi*(i+1)/n))/(rhoW*g);p.initial_flow=0;net.pipes.push_back(p);
   }
   v50::PrcSolver s(net);
   for(int it=0;it<=steps;it++){
    const double tau=it*c/n;
    for(int j=0;j<n;j++){
     const auto&st=s.state()[j];double x=double(j)/n;
     f<<fluid<<','<<c<<','<<n<<','<<tau<<','<<it*dt<<','<<x<<','<<(st.h[0]*rhoW*g-p0)/amp<<','<<st.q_right[0]/area*rhoW*a/amp<<','<<std::cos(2*pi*x)*std::cos(2*pi*tau)<<','<<std::sin(2*pi*x)*std::sin(2*pi*tau)<<'\n';
    }
    if(it<steps)s.step(dt);
   }
  }else{
   v50::gas::Network net;net.options.dt=dt;net.options.duration=steps*dt;net.options.temperature=288.706;net.options.molar_mass=molar;net.options.gas_constant=8.314;
   for(int i=0;i<n;i++){
    v50::gas::Node nd;nd.id=std::to_string(i);nd.initial_pressure=p0+amp*std::cos(2*pi*i/n);nd.boundary={{0.,(steps+1)*dt},{0.,0.}};net.nodes.push_back(nd);
    v50::gas::Pipe p;p.id=std::to_string(i);p.start=nd.id;p.end=std::to_string((i+1)%n);p.length=L/n;p.diameter=D;p.reaches=1;p.friction=0;net.pipes.push_back(p);
   }
   v50::gas::Solver s(net);
   for(int it=0;it<=steps;it++){
    const double tau=it*c/n;
    for(int j=0;j<n;j++){
     const auto&st=s.state()[j];double x=double(j)/n;
     f<<fluid<<','<<c<<','<<n<<','<<tau<<','<<it*dt<<','<<x<<','<<(st.pressure[0]-p0)/amp<<','<<st.mass_flow[0]/area*a/amp<<','<<std::cos(2*pi*x)*std::cos(2*pi*tau)<<','<<std::sin(2*pi*x)*std::sin(2*pi*tau)<<'\n';
    }
    if(it<steps)s.step(dt);
   }
  }
 }
}
