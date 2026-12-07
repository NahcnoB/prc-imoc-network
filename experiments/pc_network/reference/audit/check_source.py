from pathlib import Path
import sys,json,math
import numpy as np
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D.parent));import reference as r
rng=np.random.default_rng(55217);rows=[]
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  net=r.Network(fluid,top,2);old=r.Network(fluid,top,2,friction=0.)
  p=rng.uniform(4e6,6e6,size=net.nvars);q=rng.uniform(-500,500,size=net.nvars);phi=net.eos.phi(p);y=np.stack([q+phi,q-phi])
  actual=net.rhs(y.copy(),3.)-old.rhs(y.copy(),3.);expected=np.zeros_like(y)
  for e,(a,b) in enumerate(zip(net.offset[:-1],net.offset[1:])):
   # Independent M-variable form from the C++ source, divided by area.
   A=net.A[e];M=A*q[a:b];S=.01*M*np.abs(M)/(2*net.diameters[e]*A*net.eos.rho(p[a:b]));expected[:,a:b]=-S/A*r.L0/net.eos.c0
  rest=np.zeros_like(y);rest_rhs=net.rhs(rest.copy(),3.)
  e=float(np.max(abs(actual-expected)));rel=e/np.max(abs(expected))
  assert rel<3e-13 and np.max(abs(rest_rhs))==0
  rows.append({'fluid':fluid,'topology':top,'max_rhs_source_abs_difference':e,'relative_to_max_source':float(rel),'rest_rhs_max':float(np.max(abs(rest_rhs)))})
# Analytic spatially uniform Darcy decay. Both prescribed-pressure ends hold p0,
# and the test begins after the pressure-pulse support. No table/EOS approximation.
r.TOPO['uniform_control']={'nodes':2,'pressure_nodes':[0,1],'edges':[(0,1,1000.,.5)]}
controls=[]
for fluid in ['ng','h2']:
 for sign in [-1,1]:
  previous=None
  for nt in [20,40,80]:
   net=r.Network(fluid,'uniform_control',2);q0=sign*300.;y=np.full((2,net.nvars),q0);h=.2/nt
   for i in range(nt):y=net.step(y,3+i*h,h)
   t=.2*r.L0/net.eos.c0;k=.01/(2*.5*float(net.eos.rho(r.P0)));exact=q0/(1+k*abs(q0)*t)
   qn=(y[0]+y[1])/2;p=net.eos.pressure((y[0]-y[1])/2)
   err=float(np.max(abs(qn-exact)));row={'fluid':fluid,'sign':sign,'steps':nt,'q_max_error':err,'pressure_drift_Pa':float(np.max(abs(p-r.P0)))}
   if previous:row['observed_order']=math.log2(previous/err)
   previous=err;controls.append(row)
print(json.dumps({'source_checks':rows,'uniform_decay_controls':controls},indent=2));(D/'source_checks.json').write_text(json.dumps({'source_checks':rows,'uniform_decay_controls':controls},indent=2)+'\n')
