"""Exact graph delay/scattering control for the independent SAT/RK4 reference."""
from pathlib import Path
import numpy as np,json,math,time
from reference import Network,TOPO,P0,L0,AMP,D
class LinearEOS:
 def __init__(self,c=400.):self.c0=c
 def phi(self,p):return (np.asarray(p)-P0)/self.c0
 def pressure(self,phi):return P0+self.c0*np.asarray(phi)
 def properties(self,wp,wm):return self.pressure((wp-wm)/2),np.full_like(wp,self.c0)
 def rho(self,p):return np.asarray(p)/self.c0**2
 def chi(self,p):return np.ones_like(p)/self.c0**2

def wave_coefficients(topology,tau_end=8.):
 top=TOPO[topology];nedges=len(top['edges']);areas=np.array([np.pi*e[3]**2/4 for e in top['edges']]);nodes=[[] for _ in range(top['nodes'])]
 delay=[]
 for e,(s,t,L,d) in enumerate(top['edges']):
  nodes[s].append((e,0));nodes[t].append((e,1));delay.append(round(L/200.))
 K=math.ceil(tau_end/.2)+1;O=np.zeros((nedges,2,K))
 for k in range(K):
  for node,ports in enumerate(nodes):
   inc=np.array([O[e,1-end,k-delay[e]] if k>=delay[e] else 0. for e,end in ports])
   if node in top['pressure_nodes']:pressure=AMP if node==0 and k==0 else 0.
   else:pressure=2*sum(areas[e]*a for (e,_),a in zip(ports,inc))/sum(areas[e] for e,_ in ports)
   for (e,end),a in zip(ports,inc):O[e,end,k]=pressure-a
 return O

def exact(net,coeff,tau):
 out=[]
 def pulse(z):
  valid=(z>0)&(z<2);return np.where(valid,np.sin(np.pi*np.where(valid,z,0)/2)**6,0.)
 for e,(_,_,L,_) in enumerate(net.top['edges']):
  x=np.arange(net.N[e]+1)*net.dx[e];delay=.2*np.arange(coeff.shape[-1])
  a=pulse(tau-x[:,None]/L0-delay)*coeff[e,0];b=pulse(tau-(L-x[:,None])/L0-delay)*coeff[e,1]
  out.append((P0+a.sum(axis=1)+b.sum(axis=1),net.A[e]/net.eos.c0*(a.sum(axis=1)-b.sum(axis=1))))
 return out

def metrics(net,fields,ex):
 a=b=den=pm=mm=0.
 for e,((p,M),N,dx) in enumerate(zip(ex,net.N,net.dx)):
  ep=fields[f'p_{e}']-p;em=fields[f'M_{e}']-M;w=np.ones(N+1)*dx;w[[0,-1]]/=2
  a+=sum(w*ep**2);b+=sum(w*em**2);den+=sum(w);pm=max(pm,max(abs(ep)));mm=max(mm,max(abs(em)))
 return {'p_rms_pa':float(np.sqrt(a/den)),'p_max_pa':float(pm),'M_rms_kg_s':float(np.sqrt(b/den)),'M_max_kg_s':float(mm)}
rows=[]
for topology in ['star']:
 coeff=wave_coefficients(topology)
 for m in [8,16,32,64]:
  net=Network('ng',topology,m);net.eos=LinearEOS();y=np.zeros((2,net.nvars));nt=200*m;h=8/nt;start=time.monotonic();snap=[]
  for i in range(nt):
   y=net.step(y,i*h,h)
   if (i+1)%(nt//4)==0:
    tau=(i+1)*h;f=net.fields(y,tau);snap.append({'tau':tau,**metrics(net,f,exact(net,coeff,tau))})
  row={'topology':topology,'m':m,'N':net.N,'steps':nt,'CFL':.4,'snapshots':snap,'elapsed_s_not_benchmark':time.monotonic()-start}
  for k in ['p_rms_pa','p_max_pa','M_rms_kg_s','M_max_kg_s']:row[k]=max(s[k] for s in snap)
  if rows:
   for k in ['p_rms_pa','p_max_pa','M_rms_kg_s','M_max_kg_s']:row['order_'+k]=math.log2(rows[-1][k]/row[k])
  rows.append(row);print(row,flush=True)
(D/'linear_control.json').write_text(json.dumps({'scope':'Exact constant-c source-free star wave propagation, pressure boundary timing and scattering; all delayed pulse coefficients computed analytically with delays in multiples0.2tau; no time interpolation.','rows':rows},indent=2)+'\n')
