from pathlib import Path
here=Path(__file__).resolve().parent
src=here.parent/'pc_network/solver/src/gas_composition.cpp'
s=src.read_text().replace('#include <stdexcept>','#include <stdexcept>\n#include <cstdlib>\n#include <string>')
a=s.index(' double elapsed=0;');b=s.index(' mix(time+dt);',a)
legacy=s[a:b]
alt=r'''
 const std::string mode=std::getenv("COMPOSITION_SCHEME")?std::getenv("COMPOSITION_SCHEME"):"legacy";
 req(mode=="legacy"||mode=="upwind_rk2"||mode=="muscl_rk2","unknown diagnostic transport scheme");
 if(mode=="legacy") {
LEGACY
 } else {
  // Diagnostic only: same hydraulic states, EOS, PRC stencil and coupling.
  // Conservative SSPRK2; compare first-order versus MUSCL spatial fluxes with
  // identical temporal quadrature. No production solver code is modified.
  const bool muscl=mode=="muscl_rk2";
  auto minmod=[](double x,double y){return x*y<=0?0.:std::copysign(std::min(std::abs(x),std::abs(y)),x);};
  auto euler=[&](double t,double h){
   mix(t);std::array<double,4> integrals{};
   for(std::size_t k=0;k<a.size();++k){auto& q=a[k];const std::size_t size=q.m.size();
    std::vector<double> iw(size+1),lo(size+1),anti(size+1,0),mnew(size),qlo(size),slope(size,0);
    iw[0]=q.mf[0]>0?nw[ends[k][0]]:q.w[0];iw[size]=q.mf[size]>0?q.w.back():nw[ends[k][1]];
    for(std::size_t j=1;j<size;++j)iw[j]=q.mf[j]>0?q.w[j-1]:q.w[j];
    for(std::size_t j=0;j<=size;++j)lo[j]=q.mf[j]*iw[j];
    if(muscl){
     for(std::size_t j=1;j+1<size;++j)slope[j]=minmod(q.w[j]-q.w[j-1],q.w[j+1]-q.w[j]);
     for(std::size_t j=1;j<size;++j){const std::size_t up=q.mf[j]>0?j-1:j;
      const double reconstructed=q.w[up]+(q.mf[j]>0?.5:-.5)*slope[up];
      anti[j]=h*(q.mf[j]*reconstructed-lo[j]);}
    }
    for(std::size_t j=0;j<size;++j){const double keep=q.m[j]-h*q.out[j];req(keep>=0,"diagnostic outflow CFL violated");
     const double left=h*std::max(q.mf[j],0.),right=h*std::max(-q.mf[j+1],0.);
     mnew[j]=keep+left+right;qlo[j]=keep*q.w[j]+left*iw[j]+right*iw[j+1];
     req(positive(mnew[j]),"diagnostic nonpositive mass");
     d.max_outflow_cfl=std::max(d.max_outflow_cfl,h*q.out[j]/q.m[j]);d.min_cell_mass=std::min(d.min_cell_mass,mnew[j]);}
    // Flux-corrected antidiffusion: pairwise conservative, enforces 0<=q_H2<=m.
    // This limiter adjusts fluxes, never clips mass or mass fractions.
    std::vector<double> rp(size,1),rm(size,1);
    for(std::size_t j=0;j<size;++j){const double pp=std::max(anti[j],0.)+std::max(-anti[j+1],0.);
     const double pm=std::max(-anti[j],0.)+std::max(anti[j+1],0.);
     if(pp>0)rp[j]=std::min(1.,std::max(0.,mnew[j]-qlo[j])/pp);
     if(pm>0)rm[j]=std::min(1.,std::max(0.,qlo[j])/pm);}
    for(std::size_t j=1;j<size;++j)anti[j]*=anti[j]>0?std::min(rm[j-1],rp[j]):std::min(rp[j-1],rm[j]);
    for(std::size_t j=0;j<size;++j){const double species=qlo[j]+anti[j]-anti[j+1];q.m[j]=mnew[j];q.w[j]=species/mnew[j];fraction(q.w[j]);}
    integrals[0]+=h*(q.mf.front()-q.mf.back());integrals[1]+=h*(lo.front()-lo.back());
   }
   for(std::size_t i=0;i<ext.size();++i){integrals[2]+=h*ext[i];integrals[3]+=h*ext[i]*(ext[i]>0?eos.mass_fraction(n.nodes[i].supply_y.at(t)):nw[i]);}
   return integrals;
  };
  double elapsed=0;
  while(elapsed<dt){double limit=std::numeric_limits<double>::infinity();for(const auto& q:a)for(std::size_t j=0;j<q.m.size();++j)if(q.out[j]>0)limit=std::min(limit,q.m[j]/q.out[j]);
   const double h=std::min(dt-elapsed,.45*limit);req(positive(h)&&elapsed+h>elapsed&&d.substeps<1000000,"diagnostic transport substep failure");
   const auto old=a;const auto first=euler(time+elapsed,h),second=euler(time+elapsed+h,h);
   for(std::size_t k=0;k<a.size();++k)for(std::size_t j=0;j<a[k].m.size();++j){const double species=.5*(old[k].m[j]*old[k].w[j]+a[k].m[j]*a[k].w[j]);
    a[k].m[j]=.5*(old[k].m[j]+a[k].m[j]);a[k].w[j]=species/a[k].m[j];fraction(a[k].w[j]);}
   d.pipe_boundary_mass_integral+=.5*(first[0]+second[0]);d.pipe_boundary_h2_integral+=.5*(first[1]+second[1]);
   d.external_mass_integral+=.5*(first[2]+second[2]);d.external_h2_integral+=.5*(first[3]+second[3]);
   elapsed+=h;++d.substeps;
  }
 }
'''.replace('LEGACY',legacy)
(here/'solver/src/gas_composition.cpp').write_text(s[:a]+alt+s[b:])
