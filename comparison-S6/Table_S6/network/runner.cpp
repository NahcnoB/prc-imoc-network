#include "v50/gas_io.hpp"
#include "yow.hpp"
#include "box.hpp"
// Unified comparison harness. Hydraulic sources and comparator headers are unchanged.
// All methods use the same timed observer; alignment and output are outside the timer.
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <type_traits>
using namespace v50::gas;using yow_comparison::Yow;using implicit_comparison::Box;using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
void require(bool v,const char*s){if(!v)throw std::runtime_error(s);}
struct Sample{double t;std::vector<double> p;};
struct Result{double init=0,wall=0,cpu=0,assembly=0,factor=0,linear=0,audit=0,cont=0,mom=0,linear_res=0,be=0,yow_identity=0,mass0=0,global=0,local=0,interp_rms=0,interp_max=0;std::size_t nit=0;int maxnit=0;Diagnostics d;std::vector<Sample>native,samples,quadratic_samples;std::vector<State> final;std::vector<double>pipe0,pipe_max;};
template<class S>Result integrate(Network n){
 Result r;auto tic=Clock::now();S s(n);r.init=elapsed(tic);r.mass0=s.diagnostics().gas_mass;const double b2=n.options.gas_constant*n.options.temperature/n.options.molar_mass;
 auto old=s.state();std::vector<long double>cum(old.size());r.pipe0.resize(old.size());r.pipe_max.resize(old.size());for(std::size_t k=0;k<old.size();++k){long double sum=0;for(std::size_t j=0;j<old[k].pressure.size();++j)sum+=(j==0||j+1==old[k].pressure.size()?.5:1.)*old[k].pressure[j];r.pipe0[k]=double(sum*old[k].area*old[k].dx/b2);}
 r.native.reserve(std::size_t(n.options.duration/n.options.dt)+2);const auto cpu=std::clock();tic=Clock::now();s.run([&](const S&q){const auto&d=q.diagnostics();r.native.push_back({d.time,q.node_pressures()});if(d.steps==0)return;long double total=0;for(std::size_t k=0;k<old.size();++k){const auto&a=old[k];const auto&b=q.state()[k];long double dm=0;for(std::size_t j=0;j<a.pressure.size();++j)dm+=(j==0||j+1==a.pressure.size()?.5:1.)*(static_cast<long double>(b.pressure[j])-a.pressure[j]);dm*=a.area*a.dx/b2;const double f0=a.mass_flow.front()-a.mass_flow.back(),f1=b.mass_flow.front()-b.mass_flow.back();cum[k]+=dm-.5*d.dt*(f0+f1);r.pipe_max[k]=std::max(r.pipe_max[k],std::abs(double(cum[k])));total+=cum[k];}r.global=std::max(r.global,std::abs(double(total)));old=q.state();});r.wall=elapsed(tic);r.cpu=double(std::clock()-cpu)/CLOCKS_PER_SEC;r.d=s.diagnostics();r.final=s.state();for(std::size_t k=0;k<old.size();++k)r.local=std::max(r.local,r.pipe_max[k]/r.pipe0[k]);
 if constexpr(std::is_same_v<S,Yow>){r.assembly=s.assembly_s;r.factor=s.factor_s;r.linear=s.linear_s;r.audit=s.audit_s;r.cont=0;r.mom=s.max_characteristic_kg_s;r.linear_res=s.max_linear_residual;r.yow_identity=s.max_mass_identity_kg;r.nit=s.total_newton;r.maxnit=s.max_newton;}
 else if constexpr(std::is_same_v<S,Box>){r.assembly=s.assembly_s;r.factor=s.factor_s;r.linear=s.linear_s;r.audit=s.audit_s;r.cont=s.max_continuity_pa;r.mom=s.max_momentum_kg_s;r.linear_res=s.max_linear_residual;r.be=s.max_cumulative_be_kg;r.nit=s.total_newton;r.maxnit=s.max_newton;}
 else{r.mom=r.d.max_characteristic_residual;}
 long double sum=0;std::size_t count=0,hi=1;for(std::size_t k=0;k<=std::size_t(std::llround(n.options.duration/60));++k){double t=60.*k;while(hi+1<r.native.size()&&r.native[hi].t<t)++hi;const auto&a=r.native[hi-1];const auto&b=r.native[hi];double w=(t-a.t)/(b.t-a.t);std::vector<double>p(a.p.size()),pq(a.p.size());std::size_t third=hi+1<r.native.size()?hi+1:(hi>1?hi-2:hi);for(std::size_t j=0;j<p.size();++j){p[j]=(1-w)*a.p[j]+w*b.p[j];pq[j]=p[j];double e=0;if(third!=hi&&third!=hi-1){const auto&c=r.native[third];double quad=a.p[j]*(t-b.t)*(t-c.t)/((a.t-b.t)*(a.t-c.t))+b.p[j]*(t-a.t)*(t-c.t)/((b.t-a.t)*(b.t-c.t))+c.p[j]*(t-a.t)*(t-b.t)/((c.t-a.t)*(c.t-b.t));e=p[j]-quad;pq[j]=quad;}if(n.nodes[j].id=="2"||n.nodes[j].id=="3"||n.nodes[j].id=="4"||n.nodes[j].id=="5"){sum+=e*e;++count;r.interp_max=std::max(r.interp_max,std::abs(e));}}r.samples.push_back({t,std::move(p)});r.quadratic_samples.push_back({t,std::move(pq)});}r.interp_rms=std::sqrt(double(sum/count));return r;
}
void verify_yow(Network n,const std::filesystem::path&out){
 std::ofstream f(out/"verification.csv");f<<std::setprecision(17)<<"check,value,limit\n";
 for(int seed:{0,1,2,3}){Yow jac(n);double je=jac.jacobian_check(seed);f<<"analytic_jacobian_scaled_relative_seed"<<seed<<","<<je<<",1e-7\n";require(je<1e-7,"Jacobian oracle failed");}
 for(double alpha:{.5,1.,4.}){
   Network z=n;
   for(auto&node:z.nodes){node.initial_pressure=5e6;node.boundary.values.assign(node.boundary.values.size(),node.kind==Kind::Pressure?5e6:0.);}
   for(auto&co:z.compressors){co.initial_mass_flow=0;co.allow_reverse_flow=true;co.ratio.values.assign(co.ratio.values.size(),1.);}
   for(auto&pipe:z.pipes){pipe.friction=0;pipe.initial_mass_flow=0;pipe.initial_pressures.clear();for(int j=0;j<=pipe.reaches;++j)pipe.initial_pressures.push_back(5e6+1000*std::sin(6.283185307179586*j/pipe.reaches));}
   Solver initial(z);const auto&st=initial.state().front();z.options.dt=alpha*st.dx/st.speed;z.options.duration=3*z.options.dt;
   Yow y(z);Solver p(z);y.run();p.run();double ep=0,em=0;
   for(std::size_t e=0;e<z.pipes.size();++e)for(std::size_t j=0;j<y.state()[e].pressure.size();++j){ep=std::max(ep,std::abs(y.state()[e].pressure[j]-p.state()[e].pressure[j]));em=std::max(em,std::abs(y.state()[e].mass_flow[j]-p.state()[e].mass_flow[j]));}
   f<<"sourcefree_network_pressure_C"<<alpha<<','<<ep<<",0.001\n";f<<"sourcefree_network_mass_flow_C"<<alpha<<','<<em<<",1e-6\n";require(ep<.001&&em<1e-6,"Yow/PRC network equivalence failed");
 }
 constexpr double pi=3.1415926535897932384626433832795;
 for(double friction:{0.,.01})for(int N:{24,48})for(double alpha:{.5,1.,4.}){
   Network net;net.options=n.options;net.options.temperature=288.706;net.options.molar_mass=.017376;
   double c=std::sqrt(net.options.gas_constant*net.options.temperature/net.options.molar_mass),L=1000,A=pi*.6*.6/4,amp=1000,p0=5e6;
   int steps=2*N;net.options.dt=alpha*L/(c*N);net.options.duration=steps*net.options.dt;
   net.nodes.push_back({"ring",Kind::Demand,p0+amp,{{0,net.options.duration},{0,0}}});
   Pipe p;p.id="wave";p.start=p.end="ring";p.length=L;p.diameter=.6;p.reaches=N;p.friction=friction;
   for(int j=0;j<=N;++j)p.initial_pressures.push_back(p0+amp*std::cos(2*pi*j/N));net.pipes.push_back(p);
   Yow y(net);Solver prc(net);y.run();
   const std::string suffix="_N"+std::to_string(N)+"_C"+std::to_string(alpha)+"_f"+std::to_string(friction);
   f<<"mass_identity"<<suffix<<','<<y.max_mass_identity_kg<<",1e-6\n";require(y.max_mass_identity_kg<1e-6,"Yow mass identity failed");
   if(friction==0||alpha==1.){
     prc.run();double ep=0,em=0;for(std::size_t j=0;j<y.state()[0].pressure.size();++j){ep=std::max(ep,std::abs(y.state()[0].pressure[j]-prc.state()[0].pressure[j]));em=std::max(em,std::abs(y.state()[0].mass_flow[j]-prc.state()[0].mass_flow[j]));}
     f<<"PRC_equivalence_pressure_pa"<<suffix<<','<<ep<<",0.001\n";f<<"PRC_equivalence_mass_flow_kg_s"<<suffix<<','<<em<<",1e-6\n";
     require(ep<.001&&em<1e-6,"Yow/PRC equivalence failed");
   }
   if(friction==0){double cp=0,sq=0;for(int j=0;j<N;++j){cp+=(y.state()[0].pressure[j]-p0)*std::cos(2*pi*j/N);sq+=y.state()[0].mass_flow[j]*std::sin(2*pi*j/N);}cp*=2./(N*amp);sq*=2*c/(N*A*amp);
     const double phase=steps*2*std::atan(alpha*std::tan(pi/N));double err=std::hypot(cp-std::cos(phase),sq-std::sin(phase));
     f<<"centered_box_Fourier"<<suffix<<','<<err<<",1e-7\n";require(err<1e-7,"Yow Fourier oracle failed");
   }
 }
}

void verify_box(Network n,const std::filesystem::path&out){
 std::ofstream f(out/"verification.csv");f<<std::setprecision(17)<<"check,value,limit\n";Box jac(n);double je=jac.jacobian_check();f<<"analytic_jacobian_scaled_relative,"<<je<<",1e-7\n";require(je<1e-7,"Jacobian oracle failed");
 constexpr double pi=3.1415926535897932384626433832795;
 for(int N:{24,48,96})for(double alpha:{.5,1.,4.}){Network net;net.options=n.options;net.options.temperature=288.706;net.options.molar_mass=.017376;double c=std::sqrt(net.options.gas_constant*net.options.temperature/net.options.molar_mass),L=1000,A=pi*.6*.6/4,amp=1000,p0=5e6;int steps=2*N;net.options.dt=alpha*L/(c*N);net.options.duration=steps*net.options.dt;net.nodes.push_back({"ring",Kind::Demand,p0+amp,{{0,net.options.duration},{0,0}}});Pipe p;p.id="wave";p.start=p.end="ring";p.length=L;p.diameter=.6;p.reaches=N;p.friction=0;for(int j=0;j<=N;++j)p.initial_pressures.push_back(p0+amp*std::cos(2*pi*j/N));net.pipes.push_back(p);Box s(net);s.run();double cp=0,sq=0;for(int j=0;j<N;++j){cp+=(s.state()[0].pressure[j]-p0)*std::cos(2*pi*j/N);sq+=s.state()[0].mass_flow[j]*std::sin(2*pi*j/N);}cp*=2./(N*amp);sq*=2*c/(N*A*amp);double z=2*alpha*std::tan(pi/N),mag=std::pow(std::hypot(1.,z),-steps),phase=steps*std::atan(z);double err=std::hypot(cp-mag*std::cos(phase),sq-mag*std::sin(phase));f<<"BEbox_Fourier_N"<<N<<"_C"<<alpha<<','<<err<<",1e-7\n";require(err<1e-7,"BEbox Fourier oracle failed");}
}

int main(int argc,char**argv){try{std::string input,output,method="yow";double dt=20,duration=86400,tolerance_scale=1.;bool ver=false;for(int i=1;i<argc;++i){std::string x=argv[i];if(x=="--verify"){ver=true;continue;}require(i+1<argc,"missing argument");std::string v=argv[++i];if(x=="--case")input=v;else if(x=="--output")output=v;else if(x=="--method")method=v;else if(x=="--dt")dt=std::stod(v);else if(x=="--duration")duration=std::stod(v);else if(x=="--tolerance-scale")tolerance_scale=std::stod(v);else throw std::runtime_error("unknown argument "+x);}require(!input.empty()&&!output.empty(),"case and output required");require(!std::filesystem::exists(output),"output already exists");std::filesystem::create_directories(output);auto data=read_case(input);auto n=data.network;require(std::isfinite(tolerance_scale)&&tolerance_scale>0,"invalid tolerance scale");n.options.absolute_tolerance*=tolerance_scale;n.options.relative_tolerance*=tolerance_scale;n.options.dt=dt;n.options.duration=duration;n.options.explicit_moc=method=="moc";if(ver){if(method=="box")verify_box(n,output);else verify_yow(n,output);std::cout<<"verification passed\n";return 0;}Result r;if(method=="yow")r=integrate<Yow>(n);else if(method=="box")r=integrate<Box>(n);else {require(method=="prc"||method=="moc","invalid method");r=integrate<Solver>(n);}
 std::ofstream nf(std::filesystem::path(output)/"native.csv");nf<<std::setprecision(17)<<"time_s,node_index,pressure_pa\n";for(const auto& z:r.native)for(std::size_t j=0;j<z.p.size();++j)nf<<z.t<<','<<j<<','<<z.p[j]<<'\n';
 std::ofstream ff(std::filesystem::path(output)/"final_field.csv");ff<<std::setprecision(17)<<"pipe_index,grid_index,pressure_pa,mass_flow_kg_s\n";for(std::size_t e=0;e<r.final.size();++e)for(std::size_t j=0;j<r.final[e].pressure.size();++j)ff<<e<<','<<j<<','<<r.final[e].pressure[j]<<','<<r.final[e].mass_flow[j]<<'\n';
 std::ofstream f(std::filesystem::path(output)/"timing.csv");f<<std::setprecision(17)<<"method,tolerance_scale,dt_s,steps,unknowns,init_s,integration_s,cpu_s,assembly_s,factor_s,linear_s,audit_s,total_newton,max_newton,max_cfl,max_mach,continuity_pa,characteristic_residual_kg_s,junction_kg_s,compressor_pa,linear_residual,max_yow_mass_identity_kg,be_global_residual_kg,mass0_kg,trap_global_kg,trap_global_pct,trap_pipe_pct,output_interp_rms_pa,output_interp_max_pa\n"<<method<<','<<tolerance_scale<<','<<dt<<','<<r.d.steps<<','<<r.d.global_unknowns<<','<<r.init<<','<<r.wall<<','<<r.cpu<<','<<r.assembly<<','<<r.factor<<','<<r.linear<<','<<r.audit<<','<<r.nit<<','<<r.maxnit<<','<<r.d.max_cfl<<','<<r.d.max_mach<<','<<r.cont<<','<<r.mom<<','<<r.d.max_endpoint_residual<<','<<r.d.max_compressor_pressure_residual<<','<<r.linear_res<<','<<r.yow_identity<<','<<r.be<<','<<r.mass0<<','<<r.global<<','<<100*r.global/r.mass0<<','<<100*r.local<<','<<r.interp_rms<<','<<r.interp_max<<'\n';
 std::ofstream g(std::filesystem::path(output)/"nodes.csv");g<<std::setprecision(17)<<"time_s,node_id,pressure_pa\n";for(const auto&s:r.samples)for(std::size_t j=0;j<s.p.size();++j)g<<s.t<<','<<n.nodes[j].id<<','<<s.p[j]<<'\n';std::ofstream gq(std::filesystem::path(output)/"nodes_quadratic.csv");gq<<std::setprecision(17)<<"time_s,node_id,pressure_pa\n";for(const auto&s:r.quadratic_samples)for(std::size_t j=0;j<s.p.size();++j)gq<<s.t<<','<<n.nodes[j].id<<','<<s.p[j]<<'\n';std::ofstream h(std::filesystem::path(output)/"pipes.csv");h<<std::setprecision(17)<<"pipe_id,initial_mass_kg,max_trap_residual_kg,max_trap_pct\n";for(std::size_t k=0;k<n.pipes.size();++k)h<<n.pipes[k].id<<','<<r.pipe0[k]<<','<<r.pipe_max[k]<<','<<100*r.pipe_max[k]/r.pipe0[k]<<'\n';std::cout<<method<<" dt="<<dt<<" steps="<<r.d.steps<<" wall="<<r.wall<<" global%="<<100*r.global/r.mass0<<" pipe%="<<100*r.local<<'\n';
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
