#include "v50/gas.hpp"
#include <Eigen/Core>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <filesystem>
#include <algorithm>
#include <chrono>
using namespace v50::gas;
struct Result {double seconds=0,mass_percent=0,checksum=0;Diagnostics d;std::vector<double> probes,full;};
Result one(const Network& n,int steps,bool save_full) {
 Solver solver(n);Result r;r.probes.resize((steps+1)*32);if(save_full)r.full.resize((steps+1)*n.options.reaches);
 const double m0=solver.diagnostics().gas_mass;const int N=n.options.reaches;
 auto observe=[&](int i){const auto&s=solver.state()[0];for(int j=0;j<32;++j)r.probes[i*32+j]=s.pressure[j*(N/32)];if(save_full)for(int j=0;j<N;++j)r.full[i*N+j]=s.pressure[j];r.mass_percent=std::max(r.mass_percent,100*std::abs(solver.diagnostics().gas_mass-m0)/m0);};
 const auto start=std::chrono::steady_clock::now();observe(0);
 for(int i=1;i<=steps;++i){solver.step(n.options.dt);observe(i);}
 r.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();r.d=solver.diagnostics();for(double p:r.probes)r.checksum+=p;return r;
}
int main(int argc,char**argv){try {
 if(argc!=8)throw std::runtime_error("usage: runner eos.csv mode N steps batch outdir|timing T");
 Eigen::setNbThreads(1);const std::string file=argv[1],mode=argv[2],out=argv[6];const int N=std::stoi(argv[3]),steps=std::stoi(argv[4]),batch=std::stoi(argv[5]);const double T=std::stod(argv[7]);
 if(N<32||N%32||steps<1||batch<1)throw std::runtime_error("invalid common observation grid or steps");
 Network n;n.options.temperature=283.15;n.options.molar_mass=.017427296738;
 std::ifstream f(file);std::string line;std::getline(f,line);std::vector<double>p,rho;
 while(std::getline(f,line)){std::replace(line.begin(),line.end(),',',' ');std::istringstream is(line);double a,b;if(is>>a>>b){p.push_back(a);rho.push_back(b);}}
 n.eos=std::make_shared<IsothermalEOS>(IsothermalEOS::tabulated({"HEOS wave cost","fixed previously audited Case1 table","experiment_manifest.json",n.options.temperature,n.options.molar_mass,"fixed seven-component composition"},p,rho));
 n.options.dt=T/steps;n.options.duration=T*1.000001;n.options.reaches=N;n.options.max_mach=.5;n.options.absolute_tolerance=1e-10;n.options.relative_tolerance=1e-12;
 if(mode=="MOC")n.options.explicit_moc=true;
 else if(mode=="SharedCellMidpoint")n.options.property_update=PropertyUpdate::SharedCellMidpoint;
 else if(mode=="SharedCellPredictorCorrector")n.options.property_update=PropertyUpdate::SharedCellPredictorCorrector;
 else if(mode!="FrozenFoot")throw std::runtime_error("unknown method");
 n.nodes={{"periodic",Kind::Demand,6e6,{{0,T*1.01},{0,0}}}};Pipe pipe;pipe.id="periodic";pipe.start=pipe.end="periodic";pipe.length=1000;pipe.diameter=.5;pipe.reaches=N;
 for(int j=0;j<=N;++j)pipe.initial_pressures.push_back(5e6+1e6*std::cos(2*3.14159265358979323846*j/N));n.pipes={pipe};
 const bool save=out!="timing";Result last;double sum=0,checksum=0;
 for(int b=0;b<batch;++b){last=one(n,steps,save);sum+=last.seconds;checksum+=last.checksum;}
 if(save){std::filesystem::create_directories(out);std::ofstream probes(out+"/probes.csv"),full(out+"/all_nodes.csv"),meta(out+"/diagnostics.json");probes<<std::setprecision(17);full<<std::setprecision(17);
  probes<<"time_s";for(int j=0;j<32;++j)probes<<",p"<<j;probes<<'\n';full<<"time_s";for(int j=0;j<N;++j)full<<",p"<<j;full<<'\n';
  for(int i=0;i<=steps;++i){const double t=i*n.options.dt;probes<<t;full<<t;for(int j=0;j<32;++j)probes<<','<<last.probes[i*32+j];for(int j=0;j<N;++j)full<<','<<last.full[i*N+j];probes<<'\n';full<<'\n';}
  meta<<std::setprecision(17)<<"{\"mass_max_percent\":"<<last.mass_percent<<",\"max_cfl\":"<<last.d.max_cfl<<",\"max_mach\":"<<last.d.max_mach<<",\"max_characteristic_residual\":"<<last.d.max_characteristic_residual<<",\"max_endpoint_residual\":"<<last.d.max_endpoint_residual<<",\"max_property_characteristic_residual\":"<<last.d.max_property_characteristic_residual<<",\"total_property_iterations\":"<<last.d.total_property_iterations<<",\"max_property_iterations\":"<<last.d.max_property_iterations<<"}\n";
 }
 std::cout<<std::setprecision(17)<<"{\"mode\":\""<<mode<<"\",\"N\":"<<N<<",\"steps\":"<<steps<<",\"batch\":"<<batch<<",\"integration_seconds_sum\":"<<sum<<",\"integration_seconds_per_run\":"<<sum/batch<<",\"checksum\":"<<checksum<<",\"accuracy_mode_with_full_grid_capture\":"<<(save?"true":"false")<<"}\n";
 return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
