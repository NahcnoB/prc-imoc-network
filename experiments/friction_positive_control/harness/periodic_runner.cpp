// Accuracy harness only. The PC-PRC solver is linked unchanged from the frozen prototype.
#include "v50/gas.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace v50::gas;
namespace {
constexpr double pi=3.1415926535897932384626433832795;
constexpr double p0=5e6,amplitude=1e6,temperature=283.15,scale_length=1000.;
double driver(double tau) {return tau>0&&tau<2?p0+amplitude*std::pow(std::sin(pi*tau/2),6):p0;}
std::string quote(const std::string& s) {std::string r="\"";for(char c:s){if(c=='\\'||c=='\"')r+='\\';r+=c;}return r+'\"';}
void ensure(bool value,const std::string& message) {if(!value)throw std::runtime_error(message);}
std::vector<double> split(const std::string& value) {
 std::stringstream in(value);std::string part;std::vector<double> result;
 while(std::getline(in,part,','))result.push_back(std::stod(part));return result;
}
}
int main(int argc,char** argv) {try {
 std::map<std::string,std::string> args{{"--fluid","ng"},{"--topology","star"},{"--m","1"},
   {"--cfl","1"},{"--mode","pc"},{"--friction","0.01"},{"--end-tau","8"},{"--output-tau","2,4,6,8"},
   {"--sample-every","0"},{"--absolute-tolerance","1e-10"},{"--relative-tolerance","1e-12"}};
 for(int i=1;i<argc;i+=2) {ensure(i+1<argc,"each option requires a value");args[argv[i]]=argv[i+1];}
 const auto fluid=args.at("--fluid"),topology=args.at("--topology"),mode=args.at("--mode");
 const int m=std::stoi(args.at("--m"));const double cfl=std::stod(args.at("--cfl"));
 const double friction=std::stod(args.at("--friction"));ensure(std::isfinite(friction)&&friction>=0,"invalid Darcy factor");
 const double end_tau=std::stod(args.at("--end-tau")),sample_every=std::stod(args.at("--sample-every"));
 ensure(m>0&&std::isfinite(cfl)&&cfl>0&&end_tau>0,"invalid m/CFL/end tau");
 ensure(fluid=="ng"||fluid=="h2","fluid must be ng or h2");
 const std::filesystem::path table=args.count("--table")?args.at("--table"):
   (std::filesystem::absolute(argv[0]).parent_path()/(fluid+"_eos.csv")).string();
 ensure(args.count("--out"),"usage: network_runner --out DIR [--topology star|loop --fluid ng|h2 --table CSV --m N --cfl X --mode pc|prc|midpoint --output-tau 2,4,6,8 --sample-every 0]");
 const std::filesystem::path out=args.at("--out");std::filesystem::create_directories(out);
 Network n;n.options.temperature=temperature;n.options.molar_mass=fluid=="ng"?.017427296738:.00201588;
 std::ifstream source(table);ensure(bool(source),"cannot open EOS table: "+table.string());
 std::string line;std::getline(source,line);std::vector<double> pressure,density;
 while(std::getline(source,line)) {std::replace(line.begin(),line.end(),',',' ');std::istringstream is(line);double p,r;if(is>>p>>r){pressure.push_back(p);density.push_back(r);}}
 n.eos=std::make_shared<IsothermalEOS>(IsothermalEOS::tabulated({fluid,"CoolProp HEOS frozen rho-PCHIP",
   table.string(),temperature,n.options.molar_mass,"fixed composition; see eos_metadata.json"},pressure,density));
 const std::string eos_mode=args.count("--eos")?args.at("--eos"):"heos";
 const auto base_eos=n.eos->evaluate(p0);
 if(eos_mode=="linear") {
   std::vector<double> lp{3e6,7e6},lr;
   for(double p:lp)lr.push_back(base_eos.density+base_eos.drho_dp*(p-p0));
   n.eos=std::make_shared<IsothermalEOS>(IsothermalEOS::tabulated({fluid,"analytic affine rho(p)","matched HEOS rho and chi at p0",temperature,n.options.molar_mass,"diagnostic closure"},lp,lr));
 } else ensure(eos_mode=="heos","eos must be heos or linear");
 const double c0=std::sqrt(n.eos->evaluate(p0).isothermal_speed_squared),time_scale=scale_length/c0;
 const double nominal_dtau=cfl*.1/m,nominal_dt=nominal_dtau*time_scale;
 n.options.dt=nominal_dt;n.options.duration=end_tau*time_scale;n.options.max_mach=.5;
 n.options.absolute_tolerance=std::stod(args.at("--absolute-tolerance"));
 n.options.relative_tolerance=std::stod(args.at("--relative-tolerance"));
 n.options.include_gravity=false;
 if(mode=="pc"||mode=="SharedCellPredictorCorrector")n.options.property_update=PropertyUpdate::SharedCellPredictorCorrector;
 else if(mode=="prc"||mode=="FrozenFoot")n.options.property_update=PropertyUpdate::FrozenFoot;
 else if(mode=="midpoint"||mode=="SharedCellMidpoint")n.options.property_update=PropertyUpdate::SharedCellMidpoint;
 else if(mode=="shared-old"||mode=="SharedCellOld")n.options.property_update=PropertyUpdate::SharedCellOld;
 else throw std::runtime_error("unknown property mode");
 // Output times are exact step endpoints. Adding an off-grid output can shorten
 // an otherwise nominal step; this is recorded in metadata, never interpolated.
 auto snapshots=split(args.at("--output-tau"));snapshots.push_back(0);snapshots.push_back(end_tau);
 if(sample_every>0)for(std::size_t k=1;k*sample_every<end_tau;++k)snapshots.push_back(k*sample_every);
 for(double tau:snapshots)ensure(std::isfinite(tau)&&tau>=0&&tau<=end_tau,"output tau outside run");
 auto unique_sorted=[](std::vector<double>& v) {std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end(),[](double a,double b){return std::abs(a-b)<1e-12;}),v.end());};
 unique_sorted(snapshots);
 std::vector<double> schedule=snapshots;
 for(std::size_t k=1;k*nominal_dtau<end_tau-1e-12;++k)schedule.push_back(k*nominal_dtau);
 unique_sorted(schedule);
 std::vector<double> step_times;for(double tau:schedule)step_times.push_back(tau*time_scale);
 const double guard=std::nextafter(step_times.back(),std::numeric_limits<double>::infinity());
 auto node=[&](const std::string& id,Kind kind,bool driven=false) {
  Node a;a.id=id;a.kind=kind;a.initial_pressure=p0;a.boundary.times=step_times;
  for(double t:step_times)a.boundary.values.push_back(kind==Kind::Demand?0:(driven?driver(t/time_scale):p0));
  a.boundary.times.push_back(guard);a.boundary.values.push_back(kind==Kind::Demand?0:(driven?driver(guard/time_scale):p0));n.nodes.push_back(a);
 };
 auto pipe=[&](const std::string& id,const std::string& start,const std::string& end,double length,double diameter) {
  Pipe p;p.id=id;p.start=start;p.end=end;p.length=length;p.diameter=diameter;
  p.reaches=int(std::lround(length/100))*m;p.friction=friction;p.initial_mass_flow=0;
  p.initial_pressures.assign(p.reaches+1,p0);n.pipes.push_back(p);
 };
 if(topology=="periodic") {
  node("J0",Kind::Demand);pipe("P0","J0","J0",1000,.5);
  auto& p=n.pipes.back();p.initial_mass_flow=std::stod(args.at("--initial-M"));
  double ia=std::stod(args.at("--initial-amplitude"));
  for(int j=0;j<=p.reaches;++j)p.initial_pressures[j]=p0+ia*std::sin(2*pi*j/p.reaches);
 } else if(topology=="pipe") {
  node("B0",Kind::Pressure,true);node("B1",Kind::Pressure);
  pipe("P0","B0","B1",1000,.5);
 } else if(topology=="star") {
  node("B0",Kind::Pressure,true);node("J1",Kind::Demand);node("B2",Kind::Pressure);node("B3",Kind::Pressure);
  pipe("P0","B0","J1",1000,.5);pipe("P1","J1","B2",800,.4);pipe("P2","J1","B3",1200,.6);
 } else if(topology=="loop") {
  node("B0",Kind::Pressure,true);node("J1",Kind::Demand);node("J2",Kind::Demand);
  node("J3",Kind::Demand);node("J4",Kind::Demand);node("B5",Kind::Pressure);
  pipe("P0","B0","J1",1000,.5);pipe("P1","J1","J2",800,.4);pipe("P2","J2","J3",1400,.4);
  pipe("P3","J1","J4",1200,.5);pipe("P4","J4","J3",600,.5);pipe("P5","J3","B5",1000,.6);
 } else throw std::runtime_error("topology must be star or loop");
 std::ofstream geom(out/"pipes.csv");geom<<std::setprecision(17)<<"pipe,start,end,length_m,diameter_m,reaches,dx_m,darcy_friction\n";
 for(const auto& p:n.pipes)geom<<p.id<<','<<p.start<<','<<p.end<<','<<p.length<<','<<p.diameter<<','<<p.reaches<<','<<p.length/p.reaches<<','<<p.friction<<'\n';
 std::ofstream fields(out/"fields.csv"),nodes(out/"nodes.csv"),diagnostics(out/"diagnostics.csv"),boundaries(out/"boundaries.csv");
 fields<<std::setprecision(17)<<"tau,time_s,pipe,index,x_m,p_pa,m_kg_s\n";
 nodes<<std::setprecision(17)<<"tau,time_s,node,p_pa,mass_balance_kg_s\n";
 diagnostics<<std::setprecision(17)<<"tau,time_s,dt_s,max_cfl,max_mach,max_characteristic_residual_kg_s,max_endpoint_residual_kg_s,property_stages,total_property_stages,gas_mass_kg,physical_mass_residual_kg,corrected_mass_residual_kg\n";
 boundaries<<std::setprecision(17)<<"tau,time_s,node,p_pa\n";
 if(topology!="periodic")for(double t:step_times)boundaries<<t/time_scale<<','<<t<<",B0,"<<driver(t/time_scale)<<'\n';
 Solver solver(n);
 std::ofstream extrema(out/"flow_extrema.csv");extrema<<std::setprecision(17)<<"tau,min_M,max_M,min_p_pa,max_p_pa,max_Mach\n";
 auto save_extrema=[&](double tau) {
  double lo=std::numeric_limits<double>::infinity(),hi=-lo,plo=lo,phi=-lo,mach=0;
  for(const auto& state:solver.state())for(std::size_t j=0;j<state.mass_flow.size();++j){
   double M=state.mass_flow[j],p=state.pressure[j];const auto ep=n.eos->evaluate(p);
   lo=std::min(lo,M);hi=std::max(hi,M);plo=std::min(plo,p);phi=std::max(phi,p);
   mach=std::max(mach,std::abs(M)/(state.area*ep.density*std::sqrt(ep.isothermal_speed_squared)));
  }
  extrema<<tau<<','<<lo<<','<<hi<<','<<plo<<','<<phi<<','<<mach<<'\n';
 };
 save_extrema(0);
 double max_boundary_error=0,max_junction_balance=0,min_dt=nominal_dt,max_dt=0;
 auto save=[&](double tau) {
  for(std::size_t k=0;k<solver.state().size();++k) {const auto& s=solver.state()[k];
   for(std::size_t j=0;j<s.pressure.size();++j)fields<<tau<<','<<solver.diagnostics().time<<','<<s.id<<','<<j<<','<<j*s.dx<<','<<s.pressure[j]<<','<<s.mass_flow[j]<<'\n';}
 };
 save(0);std::size_t snapshot_index=1;
 const auto clock_start=std::chrono::steady_clock::now();
 for(std::size_t step=1;step<step_times.size();++step) {
  const double dt=step_times[step]-solver.diagnostics().time;min_dt=std::min(min_dt,dt);max_dt=std::max(max_dt,dt);
  solver.step(dt);const auto& d=solver.diagnostics();const double tau=schedule[step];save_extrema(tau);
  if(n.nodes[0].kind==Kind::Pressure)max_boundary_error=std::max(max_boundary_error,std::abs(solver.node_pressures()[0]-driver(d.time/time_scale)));
  for(std::size_t v=0;v<n.nodes.size();++v) {
   double balance=0;for(std::size_t k=0;k<n.pipes.size();++k) {
    if(n.pipes[k].start==n.nodes[v].id)balance+=solver.state()[k].mass_flow.front();
    if(n.pipes[k].end==n.nodes[v].id)balance-=solver.state()[k].mass_flow.back();}
   if(n.nodes[v].kind==Kind::Demand)max_junction_balance=std::max(max_junction_balance,std::abs(balance));
   nodes<<tau<<','<<d.time<<','<<n.nodes[v].id<<','<<solver.node_pressures()[v]<<','<<balance<<'\n';
  }
  diagnostics<<tau<<','<<d.time<<','<<dt<<','<<d.max_cfl<<','<<d.max_mach<<','<<d.max_characteristic_residual<<','<<d.max_endpoint_residual<<','<<d.last_property_iterations<<','<<d.total_property_iterations<<','<<d.gas_mass<<','<<d.physical_mass_residual<<','<<d.corrected_mass_residual<<'\n';
  if(snapshot_index<snapshots.size()&&std::abs(tau-snapshots[snapshot_index])<1e-11) {save(snapshots[snapshot_index]);++snapshot_index;}
 }
 ensure(snapshot_index==snapshots.size(),"not all requested snapshots were written");
 const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-clock_start).count();
 const auto& d=solver.diagnostics();
 if(n.options.property_update==PropertyUpdate::SharedCellPredictorCorrector)
  ensure(d.total_property_iterations==2*d.steps&&d.max_property_iterations==2,"PC solver did not use exactly two stages");
 std::ofstream closure(out/"closure.json");closure<<std::setprecision(17)<<"{\"mode\":\""<<eos_mode<<"\",\"rho0\":"<<base_eos.density<<",\"chi0\":"<<base_eos.drho_dp<<"}\n";
 std::ofstream meta(out/"run.json");meta<<std::setprecision(17)<<"{\n"
  <<"  \"fluid\": "<<quote(fluid)<<",\n  \"topology\": "<<quote(topology)<<",\n  \"mode\": "<<quote(mode)<<",\n"
  <<"  \"eos_table\": "<<quote(std::filesystem::absolute(table).string())<<",\n"
  <<"  \"m\": "<<m<<",\n  \"nominal_cfl\": "<<cfl<<",\n  \"c0_m_s\": "<<c0<<",\n"
  <<"  \"p0_pa\": "<<p0<<",\n  \"amplitude_pa\": "<<(topology=="periodic"?std::stod(args.at("--initial-amplitude")):amplitude)<<",\n  \"temperature_k\": "<<temperature<<",\n"
  <<"  \"molar_mass_kg_mol\": "<<n.options.molar_mass<<",\n  \"duration_s\": "<<d.time<<",\n"
  <<"  \"end_tau\": "<<end_tau<<",\n  \"nominal_dt_s\": "<<nominal_dt<<",\n  \"min_dt_s\": "<<min_dt<<",\n  \"max_dt_s\": "<<max_dt<<",\n"
  <<"  \"steps\": "<<d.steps<<",\n  \"snapshot_count_including_initial\": "<<snapshots.size()<<",\n"
  <<"  \"max_cfl\": "<<d.max_cfl<<",\n  \"max_mach\": "<<d.max_mach<<",\n"
  <<"  \"max_boundary_error_pa\": "<<max_boundary_error<<",\n  \"max_junction_balance_kg_s\": "<<max_junction_balance<<",\n"
  <<"  \"max_characteristic_residual_kg_s\": "<<d.max_characteristic_residual<<",\n"
  <<"  \"total_property_stages\": "<<d.total_property_iterations<<",\n  \"max_property_stages\": "<<d.max_property_iterations<<",\n"
  <<"  \"absolute_tolerance_kg_s\": "<<n.options.absolute_tolerance<<",\n  \"relative_tolerance\": "<<n.options.relative_tolerance<<",\n"
  <<"  \"elapsed_with_output_s\": "<<elapsed<<",\n"
  <<"  \"darcy_friction\": "<<friction<<",\n"
  <<"  \"source_terms\": \"fixed Darcy friction, gravity=false\",\n"
  <<"  \"boundary\": \"For periodic diagnostic, no prescribed pressure boundary: one self-loop pipe at a demand-zero common junction. Initial sine pressure and uniform mass flow are supplied by CLI. Otherwise original pressure pulse.\",\n"
  <<"  \"output\": \"All pipe grid points, including each pipe-side junction mass flow. Snapshot states are exact step endpoints without interpolation. Off-grid snapshot requests split nominal steps. Elapsed time includes output and is not a performance benchmark.\"\n}\n";
 std::cout<<out<<" "<<fluid<<" "<<topology<<" m="<<m<<" CFL="<<cfl<<" steps="<<d.steps<<" max Mach="<<d.max_mach<<" junction residual="<<max_junction_balance<<"\n";
 return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
