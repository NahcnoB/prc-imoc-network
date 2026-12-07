#include "v50/gas_composition.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace v50::gas {
namespace {
void req(bool ok,const char* m){if(!ok)throw std::runtime_error(std::string("gas composition: ")+m);}
bool positive(double x){return std::isfinite(x)&&x>0;}
void fraction(double w){req(std::isfinite(w)&&w>=0&&w<=1,"invalid fraction; clipping is forbidden");}
std::vector<double> external(const Network& n,const std::vector<State>& s,const std::vector<CompressorState>& c,
 const std::vector<std::array<int,2>>& ends,const std::vector<std::array<int,2>>& ce,double t){
 std::vector<double> e(n.nodes.size());
 for(std::size_t k=0;k<s.size();++k){e[ends[k][0]]+=s[k].mass_flow.front();e[ends[k][1]]-=s[k].mass_flow.back();}
 for(std::size_t k=0;k<c.size();++k){e[ce[k][0]]+=c[k].mass_flow;e[ce[k][1]]-=c[k].mass_flow;}
 for(std::size_t i=0;i<e.size();++i)if(n.nodes[i].kind==Kind::Demand)e[i]=-n.nodes[i].boundary.at(t);
 return e;
}
}
double hydrogen_inventory(const Network& n,const std::vector<State>& s){
 req(bool(n.mixture_eos),"missing mixture EOS");long double sum=0;
 for(const auto& p:s)for(std::size_t j=0;j<p.y.size();++j)sum+=p.area*p.dx*(j==0||j+1==p.y.size()?.5L:1.L)*n.mixture_eos->evaluate(p.pressure[j],p.y[j]).density*n.mixture_eos->mass_fraction(p.y[j]);
 return static_cast<double>(sum);
}
double external_hydrogen_rate(const Network& n,const std::vector<State>& s,const std::vector<CompressorState>& c,
 const std::vector<double>& ny,const std::vector<std::array<int,2>>& ends,const std::vector<std::array<int,2>>& ce,double t){
 const auto ext=external(n,s,c,ends,ce,t);double q=0;
 for(std::size_t i=0;i<ext.size();++i)q+=ext[i]*n.mixture_eos->mass_fraction(ext[i]>0?n.nodes[i].supply_y.at(t):ny[i]);return q;
}
CompositionCandidate transport_composition(const Network& n,const std::vector<State>& s,const std::vector<CompressorState>& comps,
 const std::vector<double>& ny,const std::vector<std::array<int,2>>& ends,const std::vector<std::array<int,2>>& ce,double time,double dt){
 req(bool(n.mixture_eos)&&positive(dt)&&std::isfinite(time),"invalid mixture transport request");
 req(!s.empty()&&s.size()==n.pipes.size()&&ends.size()==s.size()&&ny.size()==n.nodes.size()&&ce.size()==comps.size(),"transport topology/state dimensions disagree");
 for(const auto& pair:ends)for(int i:pair)req(i>=0&&static_cast<std::size_t>(i)<n.nodes.size(),"invalid pipe endpoint index");
 for(const auto& pair:ce)for(int i:pair)req(i>=0&&static_cast<std::size_t>(i)<n.nodes.size(),"invalid compressor endpoint index");
 const auto& eos=*n.mixture_eos;const auto ext=external(n,s,comps,ends,ce,time);
 struct Work{std::vector<double> m,w,mf,out,rho,q_old;};std::vector<Work> a(s.size());
 CompositionCandidate result;result.pipes.resize(s.size());auto& d=result.diagnostics;
 d.min_cell_mass=std::numeric_limits<double>::infinity();double m0=0,h0=0;
 for(std::size_t k=0;k<s.size();++k){const auto& p=s[k];auto& q=a[k];auto& r=result.pipes[k];const auto size=p.pressure.size();
  req(size>=2&&p.y.size()==size&&p.mass_flow.size()==size&&positive(p.area)&&positive(p.dx),"invalid pipe transport arrays");
  q.m.resize(size);q.w.resize(size);q.rho.resize(size);q.out.resize(size);q.q_old.resize(size);q.mf.resize(size+1);q.mf.front()=p.mass_flow.front();q.mf.back()=p.mass_flow.back();
  for(std::size_t j=1;j<size;++j)q.mf[j]=.5*(p.mass_flow[j-1]+p.mass_flow[j]);
  for(std::size_t j=0;j<size;++j){q.rho[j]=eos.evaluate(p.pressure[j],p.y[j]).density;q.m[j]=q.rho[j]*p.area*p.dx*(j==0||j+1==size?.5:1.);q.w[j]=eos.mass_fraction(p.y[j]);q.q_old[j]=q.m[j]*q.w[j];
   req(std::isfinite(q.mf[j])&&std::isfinite(q.mf[j+1]),"nonfinite face flow");q.out[j]=std::max(-q.mf[j],0.)+std::max(q.mf[j+1],0.);
   req(positive(q.m[j]-dt*(q.mf[j+1]-q.mf[j])),"frozen-flow step depletes cell total mass; reduce or reject the coupled step");
   d.min_cell_mass=std::min(d.min_cell_mass,q.m[j]);m0+=q.m[j];h0+=q.q_old[j];
   d.max_advective_cfl=std::max(d.max_advective_cfl,std::abs(p.mass_flow[j])/(q.rho[j]*p.area)*dt/p.dx);}
  r.m_old=q.m;
 }
 std::vector<double> nw(ny.size());for(std::size_t i=0;i<ny.size();++i)nw[i]=eos.mass_fraction(ny[i]);
 auto mix=[&](double t){const auto count=n.nodes.size();Eigen::MatrixXd matrix=Eigen::MatrixXd::Zero(count,count);Eigen::VectorXd rhs=Eigen::VectorXd::Zero(count);std::vector<double> incoming(count);
  for(std::size_t i=0;i<count;++i){incoming[i]=std::max(ext[i],0.);if(ext[i]>0)rhs[i]=ext[i]*eos.mass_fraction(n.nodes[i].supply_y.at(t));}
  for(std::size_t k=0;k<s.size();++k){double f=s[k].mass_flow.front(),b=s[k].mass_flow.back();if(f<0){incoming[ends[k][0]]-=f;rhs[ends[k][0]]-=f*a[k].w.front();}if(b>0){incoming[ends[k][1]]+=b;rhs[ends[k][1]]+=b*a[k].w.back();}}
  for(std::size_t k=0;k<comps.size();++k){double f=comps[k].mass_flow;req(std::isfinite(f),"nonfinite compressor flow");if(f==0)continue;int up=ce[k][f>0?0:1],down=ce[k][f>0?1:0];incoming[down]+=std::abs(f);matrix(down,up)-=std::abs(f);}
  for(std::size_t i=0;i<count;++i)if(incoming[i]>0)matrix(i,i)+=incoming[i];else{matrix(i,i)=1;rhs[i]=nw[i];}
  Eigen::FullPivLU<Eigen::MatrixXd> lu(matrix);req(lu.isInvertible(),"compressor composition mixing is undetermined");auto mixed=lu.solve(rhs).eval();
  req(mixed.allFinite()&&(matrix*mixed-rhs).lpNorm<Eigen::Infinity>()<=1e-12*(1+rhs.lpNorm<Eigen::Infinity>()),"node composition linear residual");
  for(std::size_t i=0;i<count;++i){fraction(mixed[i]);nw[i]=mixed[i];}
 };
 double elapsed=0;
 while(elapsed<dt){double limit=std::numeric_limits<double>::infinity();for(const auto& q:a)for(std::size_t j=0;j<q.m.size();++j)if(q.out[j]>0)limit=std::min(limit,q.m[j]/q.out[j]);
  const double h=std::min(dt-elapsed,.9*limit);req(positive(h)&&elapsed+h>elapsed&&d.substeps<1000000,"cannot complete positive finite transport substeps");mix(time+elapsed);
  for(std::size_t k=0;k<a.size();++k){auto& q=a[k];const auto size=q.m.size();std::vector<double> iw(size+1);iw[0]=q.mf[0]>0?nw[ends[k][0]]:q.w[0];iw[size]=q.mf[size]>0?q.w.back():nw[ends[k][1]];
   for(std::size_t j=1;j<size;++j)iw[j]=q.mf[j]>0?q.w[j-1]:q.w[j];
   d.pipe_boundary_mass_integral+=h*(q.mf.front()-q.mf.back());d.pipe_boundary_h2_integral+=h*(q.mf.front()*iw.front()-q.mf.back()*iw.back());
   for(std::size_t j=0;j<size;++j){double keep=q.m[j]-h*q.out[j],left=h*std::max(q.mf[j],0.),right=h*std::max(-q.mf[j+1],0.);req(keep>=0,"outflow CFL violated");
    double mass=keep+left+right,species=keep*q.w[j]+left*iw[j]+right*iw[j+1];req(positive(mass),"nonpositive updated cell mass");double w=species/mass;fraction(w);
    d.max_outflow_cfl=std::max(d.max_outflow_cfl,h*q.out[j]/q.m[j]);d.min_cell_mass=std::min(d.min_cell_mass,mass);q.m[j]=mass;q.w[j]=w;}}
  for(std::size_t i=0;i<ext.size();++i){d.external_mass_integral+=h*ext[i];d.external_h2_integral+=h*ext[i]*(ext[i]>0?eos.mass_fraction(n.nodes[i].supply_y.at(time+elapsed)):nw[i]);}
  elapsed+=h;++d.substeps;
 }
 mix(time+dt);result.node_y.resize(nw.size());for(std::size_t i=0;i<nw.size();++i){result.node_y[i]=eos.mole_fraction(nw[i]);eos.evaluate(n.nodes[i].initial_pressure,result.node_y[i]);}
 double m1=0,h1=0;
 for(std::size_t k=0;k<a.size();++k){auto& r=result.pipes[k];const auto& q=a[k];r.m_fv=q.m;r.w_fv=q.w;r.y.resize(q.w.size());r.drho_y.resize(q.w.size());r.q_fv.resize(q.w.size());
  for(std::size_t j=0;j<q.w.size();++j){r.y[j]=eos.mole_fraction(q.w[j]);r.drho_y[j]=eos.evaluate(s[k].pressure[j],r.y[j]).density-q.rho[j];r.q_fv[j]=q.m[j]*q.w[j];m1+=q.m[j];h1+=r.q_fv[j];}}
 d.junction_mass_imbalance=d.pipe_boundary_mass_integral-d.external_mass_integral;d.junction_h2_imbalance=d.pipe_boundary_h2_integral-d.external_h2_integral;
 d.fv_mass_residual=m1-m0-d.pipe_boundary_mass_integral;d.fv_h2_residual=h1-h0-d.pipe_boundary_h2_integral;return result;
}
}
