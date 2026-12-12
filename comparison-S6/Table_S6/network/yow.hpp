#pragma once
// Independent network implementation of the inertial-multiplier iMOC
// characteristics in Koo (2022), Eq. (12), attributed there to Yow.
// Fixed-composition ideal-isothermal specialization; source retained implicitly.
// The original PRC files are linked read-only and are not edited by this code.
#include "v50/gas.hpp"
#include <Eigen/SparseLU>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_map>
namespace yow_comparison {
using namespace v50::gas;
class Yow {
 using Sparse=Eigen::SparseMatrix<double>;using Triplet=Eigen::Triplet<double>;
 Network net_;std::vector<State> state_;std::vector<CompressorState> compressors_;
 std::vector<double> pressures_;Diagnostics diag_;
 struct Map{std::vector<int> p,m;int a,b;double coeff;};std::vector<Map> map_;std::vector<std::array<int,2>> comp_;
 int unknowns_=0;double b2_=0;Eigen::VectorXd x_,old_;Sparse jac_;Eigen::SparseLU<Sparse> lu_;bool pattern_=false;
 std::vector<Triplet> tri_work_;std::vector<std::vector<double>> source_work_,old_source_;
 static constexpr double ps=1e6,ms=100.;
 static std::chrono::steady_clock::time_point profile_now(){
#if NET_PROFILE
 return std::chrono::steady_clock::now();
#else
 return {};
#endif
 }
 static double seconds(std::chrono::steady_clock::time_point t){
#if NET_PROFILE
 return std::chrono::duration<double>(profile_now()-t).count();
#else
 (void)t;return 0;
#endif
 }
 static void check(bool v,const char*s){if(!v)throw std::runtime_error(s);}
 double source(const Map&a,double p,double m)const{return a.coeff*m*std::abs(m)/p;}
 void prepare_old_source(){old_source_.resize(map_.size());for(std::size_t e=0;e<map_.size();++e){const auto&a=map_[e];auto&v=old_source_[e];v.resize(a.p.size());for(std::size_t j=0;j<a.p.size();++j)v[j]=source(a,ps*old_[a.p[j]],ms*old_[a.m[j]]);}}
 void residual(const Eigen::VectorXd& x,const Eigen::VectorXd& old,double dt,double t,Eigen::VectorXd& r,bool deriv){
  r.setZero(unknowns_);auto& tri=tri_work_;if(deriv){tri.clear();tri.reserve(8*unknowns_);}source_work_.resize(map_.size());int row=0;
  auto add=[&](int col,double v){if(deriv)tri.emplace_back(row,col,v);};
  for(std::size_t e=0;e<map_.size();++e){const auto&a=map_[e];const auto&s=state_[e];
   auto& cached=source_work_[e];cached.resize(a.p.size());for(std::size_t j=0;j<a.p.size();++j)cached[j]=source(a,ps*x[a.p[j]],ms*x[a.m[j]]);
   const double alpha=s.speed*dt/s.dx;
   const double k=.5*(1.+1./(alpha*alpha)),l=.5*(1.-1./(alpha*alpha));
   const double h=dt/(2.*alpha*alpha),bp=s.area*ps/(s.speed*alpha*ms);
   for(std::size_t j=1;j<a.p.size();++j){int pl=a.p[j-1],pr=a.p[j],ml=a.m[j-1],mr=a.m[j];
    double pL=ps*x[pl],pR=ps*x[pr],mL=ms*x[ml],mR=ms*x[mr];
    double sL=cached[j-1],sR=cached[j],soL=old_source_[e][j-1],soR=old_source_[e][j];
    // C+ ends at the right point, C- at the left point.
    r[row]=k*x[mr]-l*x[ml]+bp*x[pr]-k*old[ml]+l*old[mr]-bp*old[pl]+h*(soL+sR)/ms;
    add(mr,k+2*h*a.coeff*std::abs(mR)/pR);add(ml,-l);add(pr,bp-h*sR*ps/(pR*ms));++row;
    r[row]=k*x[ml]-l*x[mr]-bp*x[pl]-k*old[mr]+l*old[ml]+bp*old[pr]+h*(soR+sL)/ms;
    add(ml,k+2*h*a.coeff*std::abs(mL)/pL);add(mr,-l);add(pl,-bp-h*sL*ps/(pL*ms));++row;
   }
  }

  for(std::size_t v=0;v<net_.nodes.size();++v){const auto&n=net_.nodes[v];if(n.kind==Kind::Pressure){r[row]=x[v]-n.boundary.at(t)/ps;add(v,1);}
   else {r[row]=n.boundary.at(t)/ms;for(const auto&a:map_){if(a.a==int(v)){r[row]+=x[a.m.front()];add(a.m.front(),1);}if(a.b==int(v)){r[row]-=x[a.m.back()];add(a.m.back(),-1);}}
    for(std::size_t k=0;k<comp_.size();++k){int q=unknowns_-int(comp_.size())+int(k);if(comp_[k][0]==int(v)){r[row]+=x[q];add(q,1);}if(comp_[k][1]==int(v)){r[row]-=x[q];add(q,-1);}}
   }++row;
  }
  for(std::size_t k=0;k<comp_.size();++k){double ratio=net_.compressors[k].ratio.at(t);r[row]=x[comp_[k][1]]-ratio*x[comp_[k][0]];add(comp_[k][1],1);add(comp_[k][0],-ratio);++row;}
  check(row==unknowns_,"Yow system is not square");if(deriv){jac_.resize(unknowns_,unknowns_);jac_.setFromTriplets(tri.begin(),tri.end());jac_.makeCompressed();}
 }
 double criterion(const Eigen::VectorXd&r,double mtol) const {int row=0;double z=0;for(const auto&a:map_)for(std::size_t j=1;j<a.p.size();++j){z=std::max(z,std::abs(r[row++])*ms/mtol);z=std::max(z,std::abs(r[row++])*ms/mtol);}for(const auto&n:net_.nodes)z=std::max(z,std::abs(r[row++])*(n.kind==Kind::Pressure?ps/1e-5:ms/mtol));for(std::size_t k=0;k<comp_.size();++k)z=std::max(z,std::abs(r[row++])*ps/1e-5);return z;}
 bool positive(const Eigen::VectorXd&x)const{for(std::size_t i=0;i<net_.nodes.size();++i)if(x[i]<=0||!std::isfinite(x[i]))return false;for(const auto&a:map_)for(int p:a.p)if(x[p]<=0||!std::isfinite(x[p]))return false;return x.allFinite();}
 void export_state(){for(std::size_t i=0;i<pressures_.size();++i)pressures_[i]=ps*x_[i];for(std::size_t k=0;k<map_.size();++k){auto&s=state_[k];const auto&a=map_[k];for(std::size_t j=0;j<a.p.size();++j){s.pressure[j]=ps*x_[a.p[j]];s.mass_flow[j]=ms*x_[a.m[j]];}}for(std::size_t k=0;k<comp_.size();++k)compressors_[k]={net_.compressors[k].id,ms*x_[unknowns_-int(comp_.size())+int(k)],net_.compressors[k].ratio.at(diag_.time),pressures_[comp_[k][0]],pressures_[comp_[k][1]]};}
 public:
 double assembly_s=0,factor_s=0,linear_s=0,audit_s=0,max_characteristic_kg_s=0,max_linear_residual=0,max_mass_identity_kg=0;
 std::size_t total_newton=0;int max_newton=0;
 explicit Yow(Network n):net_(std::move(n)){
  // Reuse unchanged input validation and initial fields only; no PRC time step.
  Solver validated(net_);state_=validated.state();compressors_=validated.compressor_state();pressures_=validated.node_pressures();diag_=validated.diagnostics();b2_=net_.options.gas_constant*net_.options.temperature/net_.options.molar_mass;
  std::unordered_map<std::string,int> ids;for(std::size_t i=0;i<net_.nodes.size();++i)ids[net_.nodes[i].id]=int(i);unknowns_=int(ids.size());
  for(std::size_t k=0;k<state_.size();++k){const auto&p=net_.pipes[k];const auto&s=state_[k];Map a;a.a=ids.at(p.start);a.b=ids.at(p.end);a.p.resize(s.pressure.size());a.m.resize(s.mass_flow.size());a.p.front()=a.a;a.p.back()=a.b;for(std::size_t j=1;j+1<a.p.size();++j)a.p[j]=unknowns_++;for(auto&m:a.m)m=unknowns_++;a.coeff=p.friction*b2_/(2*p.diameter*s.area);map_.push_back(a);}
  for(const auto&c:net_.compressors){comp_.push_back({ids.at(c.start),ids.at(c.end)});++unknowns_;}
  x_.setZero(unknowns_);for(std::size_t i=0;i<pressures_.size();++i)x_[i]=pressures_[i]/ps;for(std::size_t k=0;k<map_.size();++k)for(std::size_t j=0;j<map_[k].p.size();++j){x_[map_[k].p[j]]=state_[k].pressure[j]/ps;x_[map_[k].m[j]]=state_[k].mass_flow[j]/ms;}for(std::size_t k=0;k<comp_.size();++k)x_[unknowns_-int(comp_.size())+int(k)]=compressors_[k].mass_flow/ms;diag_.global_unknowns=unknowns_;
 }
 void step(double dt){
  old_=x_;prepare_old_source();double t=diag_.time+dt,scale=1.;for(const auto&s:state_)for(double m:s.mass_flow)scale=std::max(scale,std::abs(m));for(const auto&n:net_.nodes)if(n.kind==Kind::Demand)scale=std::max(scale,std::abs(n.boundary.at(t)));const double mtol=net_.options.absolute_tolerance+net_.options.relative_tolerance*scale;
  Eigen::VectorXd r(unknowns_);int nit=0;bool have=false;for(;nit<net_.options.max_iterations;++nit){if(have&&criterion(r,mtol)<.05)break;auto tic=profile_now();residual(x_,old_,dt,t,r,true);assembly_s+=seconds(tic);if(criterion(r,mtol)<.05)break;
   tic=profile_now();/* add() retains zero entries: fixed connectivity pattern. */if(!pattern_){lu_.analyzePattern(jac_);pattern_=true;}lu_.factorize(jac_);factor_s+=seconds(tic);check(lu_.info()==Eigen::Success,"Yow factorization failed");tic=profile_now();Eigen::VectorXd delta=lu_.solve(-r);linear_s+=seconds(tic);check(lu_.info()==Eigen::Success&&delta.allFinite(),"Yow linear solve failed");max_linear_residual=std::max(max_linear_residual,(jac_*delta+r).lpNorm<Eigen::Infinity>());
   double step=1.,before=criterion(r,mtol);Eigen::VectorXd trial,rr(unknowns_);bool accepted=false;for(int ls=0;ls<25;++ls){trial=x_+step*delta;if(positive(trial)){residual(trial,old_,dt,t,rr,false);if(criterion(rr,mtol)<before||criterion(rr,mtol)<=1.){accepted=true;break;}}step*=.5;}check(accepted,"Yow Newton line search failed");x_=trial;r=rr;have=true;
  }total_newton+=nit;max_newton=std::max(max_newton,nit);
  auto tic=profile_now();if(!have)residual(x_,old_,dt,t,r,false);check(criterion(r,mtol)<.05,"Yow final residual failed");int row=0;long double mass=0;
  for(std::size_t k=0;k<map_.size();++k){const auto&a=map_[k];const auto&s=state_[k];for(std::size_t j=1;j<a.p.size();++j){max_characteristic_kg_s=std::max(max_characteristic_kg_s,std::abs(r[row++])*ms);max_characteristic_kg_s=std::max(max_characteristic_kg_s,std::abs(r[row++])*ms);}
   long double dm=0;for(std::size_t j=0;j<a.p.size();++j){const double w=(j==0||j+1==a.p.size())?.5:1.;dm+=w*ps*(static_cast<long double>(x_[a.p[j]])-old_[a.p[j]]);mass+=w*ps*x_[a.p[j]]*s.area*s.dx/b2_;const double mach=std::abs(ms*x_[a.m[j]])*s.speed/(s.area*ps*x_[a.p[j]]);check(mach<=net_.options.max_mach,"Yow Mach exceeded model bound");diag_.max_mach=std::max(diag_.max_mach,mach);}const double alpha=s.speed*dt/s.dx;
   const double f0=ms*(old_[a.m.front()]-old_[a.m.back()]),f1=ms*(x_[a.m.front()]-x_[a.m.back()]);
   const double ds=source(a,ps*x_[a.p.back()],ms*x_[a.m.back()])-source(a,ps*x_[a.p.front()],ms*x_[a.m.front()])-source(a,ps*old_[a.p.back()],ms*old_[a.m.back()])+source(a,ps*old_[a.p.front()],ms*old_[a.m.front()]);
   const double identity=double(dm*s.area*s.dx/b2_)-.5*dt*(f0+f1)+dt*dt/(4*alpha*alpha)*ds;
   max_mass_identity_kg=std::max(max_mass_identity_kg,std::abs(identity));diag_.max_cfl=std::max(diag_.max_cfl,s.speed*dt/s.dx);
  }
  for(const auto&n:net_.nodes){if(n.kind==Kind::Pressure)diag_.max_pressure_boundary_residual=std::max(diag_.max_pressure_boundary_residual,std::abs(r[row])*ps);else diag_.max_endpoint_residual=std::max(diag_.max_endpoint_residual,std::abs(r[row])*ms);++row;}
  for(std::size_t k=0;k<comp_.size();++k){diag_.max_compressor_pressure_residual=std::max(diag_.max_compressor_pressure_residual,std::abs(r[row++])*ps);check(net_.compressors[k].allow_reverse_flow||x_[unknowns_-int(comp_.size())+int(k)]*ms>=-mtol,"reverse compressor flow");}
  diag_.max_characteristic_residual=max_characteristic_kg_s;diag_.gas_mass=double(mass);diag_.time=t;diag_.dt=dt;++diag_.steps;diag_.last_newton_iterations=nit;export_state();audit_s+=seconds(tic);
 }
 double jacobian_check(int seed=0){old_=x_;prepare_old_source();if(seed){for(int j=0;j<x_.size();++j)x_[j]*=1.+.03*std::sin(double((j+1)*seed));for(const auto&a:map_)for(int j:a.m)x_[j]=.3*std::sin(double((j+1)*seed));}Eigen::VectorXd r(unknowns_),rp(unknowns_),rm(unknowns_);residual(x_,old_,13.,0.,r,true);Eigen::MatrixXd a=Eigen::MatrixXd(jac_);double error=0;for(int j=0;j<unknowns_;++j){double h=1e-5*std::max(1.,std::abs(x_[j]));auto xp=x_,xm=x_;xp[j]+=h;xm[j]-=h;residual(xp,old_,13.,0.,rp,false);residual(xm,old_,13.,0.,rm,false);for(int i=0;i<unknowns_;++i)error=std::max(error,std::abs((rp[i]-rm[i])/(2*h)-a(i,j))/std::max(1.,std::abs(a(i,j))));}return error;}
 void run(const std::function<void(const Yow&)>&obs={}){if(obs)obs(*this);std::size_t n=0;while(diag_.time<net_.options.duration){double target=std::min(net_.options.duration,(++n)*net_.options.dt);step(target-diag_.time);diag_.time=target;if(obs)obs(*this);}}
 const Network& network()const{return net_;}const std::vector<State>& state()const{return state_;}const std::vector<CompressorState>& compressor_state()const{return compressors_;}const std::vector<double>& node_pressures()const{return pressures_;}const Diagnostics& diagnostics()const{return diag_;}
};
}
