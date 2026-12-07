// Benchmark-only driver. Reads all inputs before timing and writes after timing.
#include "v50/gas_io.hpp"
#include "public_mass_audit.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace v50::gas;
using Clock=std::chrono::steady_clock;
constexpr double pi=3.1415926535897932384626433832795;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
void require(bool v,const std::string& s){if(!v)throw std::runtime_error(s);}
struct Sample{double time;std::vector<double> p;};
struct Run {double init_s=0,solve_s=0,cpu_s=0,mass0=0,physical_final=0,physical_max=0,checksum=0,max_drift=0,output_interp_rms=0,output_interp_max=0;Diagnostics diag;std::vector<Sample> samples,native;};
Run integrate(Network n,const std::filesystem::path& audit_directory={}) {
 Run r;const auto ti=Clock::now();Solver sol(std::move(n));r.init_s=elapsed(ti);r.mass0=sol.diagnostics().gas_mass;
 std::unique_ptr<PublicMassAudit> audit;if(!audit_directory.empty())audit=std::make_unique<PublicMassAudit>(sol,audit_directory);
 const auto initial=sol.node_pressures();r.samples.reserve(static_cast<std::size_t>(sol.network().options.duration/60)+2);r.native.reserve(static_cast<std::size_t>(sol.network().options.duration/sol.network().options.dt)+2);
 const auto cpu=std::clock();const auto ts=Clock::now();
 sol.run([&](const Solver& q){
  if(audit)audit->observe(q);
  const auto& d=q.diagnostics();r.physical_final+=d.physical_mass_residual;r.physical_max=std::max(r.physical_max,std::abs(r.physical_final));
  for(std::size_t i=0;i<initial.size();++i)r.max_drift=std::max(r.max_drift,std::abs(q.node_pressures()[i]-initial[i]));
  r.native.push_back({d.time,q.node_pressures()});
 });
 r.solve_s=elapsed(ts);r.cpu_s=double(std::clock()-cpu)/CLOCKS_PER_SEC;r.diag=sol.diagnostics();if(audit)audit->finish(sol);
 // All output alignment is outside the integration timer. Both methods use
 // the same piecewise-linear sampling operator on native accepted states.
 // A local quadratic comparison is an indicator, not a certified bound.
 long double square=0;std::size_t count=0,hi=1;
 for(std::size_t k=0;k<=static_cast<std::size_t>(std::llround(sol.network().options.duration/60));++k) {
  const double t=60.*k;while(hi+1<r.native.size()&&r.native[hi].time<t)++hi;
  const std::size_t lo=hi-1;const auto&a=r.native[lo];const auto&b=r.native[hi];
  const double w=(t-a.time)/(b.time-a.time);std::vector<double> p(a.p.size());
  const std::size_t third=hi+1<r.native.size()?hi+1:(lo?lo-1:hi);
  for(std::size_t j=0;j<p.size();++j) {
   p[j]=(1-w)*a.p[j]+w*b.p[j];
   const auto&c=r.native[third];double indicator=0;
   if(third!=lo&&third!=hi) {
    const double quad=a.p[j]*(t-b.time)*(t-c.time)/((a.time-b.time)*(a.time-c.time))+
      b.p[j]*(t-a.time)*(t-c.time)/((b.time-a.time)*(b.time-c.time))+
      c.p[j]*(t-a.time)*(t-b.time)/((c.time-a.time)*(c.time-b.time));
    indicator=p[j]-quad;
   }
   const auto&id=sol.network().nodes[j].id;if(id=="2"||id=="3"||id=="4"||id=="5") {square+=indicator*indicator;++count;r.output_interp_max=std::max(r.output_interp_max,std::abs(indicator));}
  }
  r.samples.push_back({t,std::move(p)});
 }
 r.output_interp_rms=count?std::sqrt(static_cast<double>(square/count)):0;
 for(const auto& s:sol.state())for(std::size_t j=0;j<s.pressure.size();++j)r.checksum+=s.pressure[j]+s.mass_flow[j];
 require(std::abs(r.diag.time-sol.network().options.duration)<1e-7,"incomplete run");
 require(r.samples.size()==std::size_t(std::llround(sol.network().options.duration/60))+1,"native 60-s outputs missing");
 return r;
}
void cfl_one_check(const Network& supplied,std::ostream& out) {
 Network a=supplied,b=supplied;const double c=std::sqrt(a.options.gas_constant*a.options.temperature/a.options.molar_mass);
 const double dx=a.pipes[0].length/a.pipes[0].reaches;for(const auto& p:a.pipes)require(std::abs(p.length/p.reaches-dx)<1e-9,"CFL-one check needs equal dx");
 a.options.dt=b.options.dt=dx/c;a.options.duration=b.options.duration=10*dx/c;a.options.explicit_moc=false;b.options.explicit_moc=true;
 Solver p(a),m(b);p.run();m.run();double pe=0,me=0;
 for(std::size_t k=0;k<p.state().size();++k)for(std::size_t j=0;j<p.state()[k].pressure.size();++j){pe=std::max(pe,std::abs(p.state()[k].pressure[j]-m.state()[k].pressure[j]));me=std::max(me,std::abs(p.state()[k].mass_flow[j]-m.state()[k].mass_flow[j]));}
 require(pe<2e-5&&me<1e-8,"CFL-one PRC/MOC mismatch");out<<"cfl_one,"<<pe<<','<<me<<"\n";
}
void wave_checks(std::ostream& out) {
 for(int N:{32,64,128})for(double cfl:{.5,.9,1.}) {
  Network net;net.options.temperature=288.706;net.options.molar_mass=.017376;net.options.gas_constant=8.314;net.options.explicit_moc=true;
  const double b=std::sqrt(net.options.gas_constant*net.options.temperature/net.options.molar_mass),L=1000,amp=1000,p0=5e6,D=.6,A=pi*D*D/4;
  net.options.dt=cfl*L/(b*N);const int steps=2*N;net.options.duration=steps*net.options.dt;
  net.nodes.push_back({"ring",Kind::Demand,p0+amp,{{0,net.options.duration},{0,0}}});
  Pipe pipe;pipe.id="p";pipe.start=pipe.end="ring";pipe.length=L;pipe.diameter=D;pipe.reaches=N;pipe.friction=0;
  for(int j=0;j<=N;++j)pipe.initial_pressures.push_back(p0+amp*std::cos(2*pi*j/N));net.pipes.push_back(pipe);
  Solver s(net);s.run();double cp=0,sq=0;
  for(int j=0;j<N;++j){cp+=(s.state()[0].pressure[j]-p0)*std::cos(2*pi*j/N);sq+=s.state()[0].mass_flow[j]*std::sin(2*pi*j/N);}
  cp*=2./(N*amp);sq*=2*b/(N*A*amp);
  const double real=1-cfl+cfl*std::cos(2*pi/N),imag=-cfl*std::sin(2*pi/N);
  const double mag=std::pow(std::hypot(real,imag),steps),angle=steps*std::atan2(imag,real);
  const double e=std::hypot(cp-mag*std::cos(angle),sq+mag*std::sin(angle));
  require(e<5e-8,"MOC Fourier oracle mismatch");out<<"wave_N"<<N<<"_C"<<cfl<<','<<e<<','<<std::hypot(cp,sq)<<"\n";
 }
}
int main(int argc,char** argv) {
 try {
  std::string input,output,method="prc";double dt=20,duration=86400;int repetitions=1,warmups=0;bool verify=false,hold=false,audit_enabled=false;
  for(int i=1;i<argc;++i){std::string x=argv[i];if(x=="--audit"){audit_enabled=true;continue;}if(x=="--verify"){verify=true;continue;}if(x=="--hold"){hold=true;continue;}require(i+1<argc,"argument value missing");std::string v=argv[++i];if(x=="--case")input=v;else if(x=="--output")output=v;else if(x=="--method")method=v;else if(x=="--dt")dt=std::stod(v);else if(x=="--duration")duration=std::stod(v);else if(x=="--repetitions")repetitions=std::stoi(v);else if(x=="--warmups")warmups=std::stoi(v);else throw std::runtime_error("unknown option "+x);}
  require(!input.empty()&&!output.empty()&&(method=="prc"||method=="moc"),"case/output/method required");
  require(!std::filesystem::exists(output),"output must be new");std::filesystem::create_directories(output);
  const auto tp=Clock::now();auto data=read_case(input);const double parse_s=elapsed(tp);
  if(verify){std::ofstream f(std::filesystem::path(output)/"verification.csv");f<<std::setprecision(17)<<"check,pressure_or_modal_error,flow_error_or_amplitude\n";cfl_one_check(data.network,f);wave_checks(f);std::cout<<"verification passed\n";return 0;}
  auto n=data.network;n.options.dt=dt;n.options.duration=duration;n.options.explicit_moc=method=="moc";
  if(hold){for(auto& p:n.nodes)p.boundary={{0,duration},{p.boundary.at(0),p.boundary.at(0)}};for(auto& c:n.compressors)c.ratio={{0,duration},{c.ratio.at(0),c.ratio.at(0)}};}
  require(!audit_enabled||(warmups==0&&repetitions==1),"audit requires one replay and zero warmups");
  for(int i=0;i<warmups;++i)integrate(n);
  std::vector<Run> runs;for(int i=0;i<repetitions;++i)runs.push_back(integrate(n,audit_enabled?std::filesystem::path(output):std::filesystem::path{}));
  std::ofstream timing(std::filesystem::path(output)/"timing.csv");timing<<std::setprecision(17)<<"rep,parse_once_s,initialization_s,integration_s,cpu_s,steps,max_cfl,max_mach,initial_mass_kg,physical_final_kg,physical_max_kg,physical_max_initial_pct,max_nodal_change_pa,checksum,characteristic_residual,junction_residual,compressor_residual_pa,output_linear_quadratic_rms_pa,output_linear_quadratic_max_pa\n";
  for(int i=0;i<repetitions;++i){const auto&r=runs[i];timing<<i<<','<<parse_s<<','<<r.init_s<<','<<r.solve_s<<','<<r.cpu_s<<','<<r.diag.steps<<','<<r.diag.max_cfl<<','<<r.diag.max_mach<<','<<r.mass0<<','<<r.physical_final<<','<<r.physical_max<<','<<100*r.physical_max/r.mass0<<','<<r.max_drift<<','<<r.checksum<<','<<r.diag.max_characteristic_residual<<','<<r.diag.max_endpoint_residual<<','<<r.diag.max_compressor_pressure_residual<<','<<r.output_interp_rms<<','<<r.output_interp_max<<'\n';}
  std::ofstream nodes(std::filesystem::path(output)/"nodes.csv");nodes<<std::setprecision(17)<<"time_s,node_id,pressure_pa\n";for(const auto&s:runs.back().samples)for(std::size_t j=0;j<n.nodes.size();++j)nodes<<s.time<<','<<n.nodes[j].id<<','<<s.p[j]<<'\n';
  std::ofstream meta(std::filesystem::path(output)/"run.json");meta<<std::setprecision(17)<<"{\"status\":\"completed\",\"method\":\""<<method<<"\",\"dt_s\":"<<dt<<",\"duration_s\":"<<duration<<",\"repetitions\":"<<repetitions<<",\"warmups\":"<<warmups<<",\"steady_hold\":"<<(hold?"true":"false")<<",\"samples\":"<<runs.back().samples.size()<<",\"compiler\":\""<<__VERSION__<<"\",\"timing_scope\":\"Diagnostic replay only. With --audit: integration includes added observer and disk output. These elapsed times are not performance evidence.\"}\n";
  std::cout<<method<<" dt="<<dt<<" completed, integration="<<runs.back().solve_s<<" s\n";
 } catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
