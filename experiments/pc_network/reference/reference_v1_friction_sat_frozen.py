#!/usr/bin/env python3
"""Independent nonlinear characteristic-variable MOL network reference.
SBP(4,2) nodal finite differences, SAT characteristic boundaries and RK4; no PRC coefficients,
characteristic-foot interpolation, Schur solve, or production solver code.
Fixed Darcy friction is added consistently to both characteristic invariants.
All topology/EOS/source terms are declared here or in shared tables.
"""
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator,CubicHermiteSpline
from numpy.polynomial.legendre import leggauss
import json,math,time,hashlib,argparse
D=Path(__file__).resolve().parent;H=D/'eos'
P0=5e6;L0=1000.;AMP=1e6;DARCY_F=0.01
TOPO={
 'star':dict(nodes=4,pressure_nodes=[0,2,3],edges=[(0,1,1000.,.5),(1,2,800.,.4),(1,3,1200.,.6)]),
 'loop':dict(nodes=6,pressure_nodes=[0,5],edges=[(0,1,1000.,.5),(1,2,800.,.4),(2,3,1400.,.4),(1,4,1200.,.5),(4,3,600.,.5),(3,5,1000.,.6)])}
class EOS:
 def __init__(self,table):
  data=np.loadtxt(table,delimiter=',',skiprows=1);self.rho=PchipInterpolator(data[:,0],data[:,1],extrapolate=False);self.chi=self.rho.derivative()
  self.c0=float(1/np.sqrt(self.chi(P0)));self.path=str(table)
  # Break at each native density-table knot. 8-point Gauss integration of
  # sqrt(rho') on 10 subintervals per native knot interval, then Hermite.
  grid=np.concatenate([np.linspace(a,b,11)[:-1] for a,b in zip(data[:-1,0],data[1:,0])]+[data[-1:,0]])
  z,w=leggauss(8);mid=(grid[1:]+grid[:-1])/2;half=np.diff(grid)/2
  integral=half*np.sum(np.sqrt(self.chi(mid[:,None]+half[:,None]*z))*w,axis=1)
  phi=np.r_[0.,np.cumsum(integral)];phi-=phi[np.argmin(abs(grid-P0))]
  self.phi=CubicHermiteSpline(grid,phi,np.sqrt(self.chi(grid)),extrapolate=False)
  self.inv=PchipInterpolator(phi,grid,extrapolate=False)
  # Exact initial zero relative characteristic primitive.
  assert abs(float(self.phi(P0)))<1e-10
  self.pmin=data[0,0];self.pmax=data[-1,0]
 def pressure(self,z):
  p=self.inv(z)
  p-=(self.phi(p)-z)/self.phi(p,1)
  return p
 def properties(self,wp,wm):
  p=self.pressure((wp-wm)/2);c=1/np.sqrt(self.chi(p));return p,c

def sbp42(u,dx):
 out=np.empty_like(u)
 out[...,2:-2]=(u[...,:-4]-8*u[...,1:-3]+8*u[...,3:-1]-u[...,4:])/(12*dx)
 out[...,0]=(-24/17*u[...,0]+59/34*u[...,1]-4/17*u[...,2]-3/34*u[...,3])/dx
 out[...,1]=(-u[...,0]+u[...,2])/(2*dx)
 out[...,2]=(4/43*u[...,0]-59/86*u[...,1]+59/86*u[...,3]-4/43*u[...,4])/dx
 out[...,3]=(3/98*u[...,0]-59/98*u[...,2]+32/49*u[...,4]-4/49*u[...,5])/dx
 out[...,-1]=(24/17*u[...,-1]-59/34*u[...,-2]+4/17*u[...,-3]+3/34*u[...,-4])/dx
 out[...,-2]=(u[...,-1]-u[...,-3])/(2*dx)
 out[...,-3]=(-4/43*u[...,-1]+59/86*u[...,-2]-59/86*u[...,-4]+4/43*u[...,-5])/dx
 out[...,-4]=(-3/98*u[...,-1]+59/98*u[...,-3]-32/49*u[...,-5]+4/49*u[...,-6])/dx
 return out

class Network:
 def __init__(self,fluid,topology,m,friction=DARCY_F):
  self.eos=EOS(H/f'{fluid}_eos.csv');self.fluid=fluid;self.name=topology;self.top=TOPO[topology];self.m=m
  self.N=[round(e[2]/100)*m for e in self.top['edges']];self.dx=[e[2]/n for e,n in zip(self.top['edges'],self.N)]
  if min(self.N)<8:raise ValueError('SBP42 requires at least eight reaches per pipe in this reference')
  if not np.isfinite(friction) or friction<0:raise ValueError('Darcy friction must be finite and nonnegative')
  self.friction=float(friction);self.diameters=[e[3] for e in self.top['edges']]
  self.A=[math.pi*e[3]**2/4 for e in self.top['edges']];self.offset=np.r_[0,np.cumsum([n+1 for n in self.N])];self.nvars=self.offset[-1]
  self.conn=[[] for _ in range(self.top['nodes'])]
  for e,(s,t,*_) in enumerate(self.top['edges']):self.conn[s].append((e,0,1));self.conn[t].append((e,-1,-1))
  self.max_junction=0.;self.max_head_jump=0.;self.max_mach=0.;self.p_lo=1e99;self.p_hi=0.;self.minrho=1e99;self.max_raw_boundary_pressure_mismatch=0.
  self.stage_pressure_min=np.inf;self.stage_pressure_max=-np.inf;self.stage_speed_max=0.;self.stage_mach_max=0.;self.stage_source_rate_max=0.;self.stage_count=0
 def views(self,y):return [y[:,a:b] for a,b in zip(self.offset[:-1],self.offset[1:])]
 def project(self,y,tau):
  yy=self.views(y)
  pulse=math.sin(math.pi*tau/2)**6 if 0.<tau<2. else 0.
  for node,ends in enumerate(self.conn):
   if node in self.top['pressure_nodes']:phi=float(self.eos.phi(P0+(AMP*pulse if node==0 else 0.)))
   else:phi=-sum(self.A[e]*(yy[e][1,j] if orient==1 else -yy[e][0,j]) for e,j,orient in ends)/sum(self.A[e] for e,_,_ in ends)
   for e,j,orient in ends:
    if orient==1:yy[e][0,j]=yy[e][1,j]+2*phi
    else:yy[e][1,j]=yy[e][0,j]-2*phi
  return y
 def rhs(self,y,tau):
  yy=self.views(y);target=self.views(self.project(y.copy(),tau));out=np.empty_like(y);oo=self.views(out)
  self.stage_count+=1
  for u,g,d,dx,diameter in zip(yy,target,oo,self.dx,self.diameters):
   p,c=self.eos.properties(u[0],u[1]);du=sbp42(u,dx)
   if not np.all(np.isfinite(p)) or not np.all(np.isfinite(c)):raise FloatingPointError('Nonfinite stage state or EOS extrapolation')
   q=(u[0]+u[1])/2;rho=self.eos.rho(p)
   # M_t+A p_x+S_M=0, S_M=f M|M|/(2 D A rho); q=M/A.
   # Consequently both invariants have source -S_M/A=-f q|q|/(2 D rho).
   sink=self.friction*q*np.abs(q)/(2*diameter*rho)
   d[0]=(-c*du[0]-sink)*L0/self.eos.c0;d[1]=(c*du[1]-sink)*L0/self.eos.c0
   self.stage_pressure_min=min(self.stage_pressure_min,float(p.min()));self.stage_pressure_max=max(self.stage_pressure_max,float(p.max()))
   self.stage_speed_max=max(self.stage_speed_max,float(c.max()));self.stage_mach_max=max(self.stage_mach_max,float(np.max(np.abs(q)/(rho*c))))
   self.stage_source_rate_max=max(self.stage_source_rate_max,float(np.max(self.friction*np.abs(q)/(diameter*rho))*L0/self.eos.c0))
   # Weak incoming SAT, H_endpoint=(17/48)*dx. Outgoing invariant remains
   # evolved. No strong projection modifies an RK stage or solution state.
   fac=L0/self.eos.c0/(dx*17/48)
   d[0,0]+=c[0]*fac*(g[0,0]-u[0,0])
   d[1,-1]+=c[-1]*fac*(g[1,-1]-u[1,-1])
  return out
 def step(self,y,t,h):
  k1=self.rhs(y,t);k2=self.rhs(y+h*k1/2,t+h/2);k3=self.rhs(y+h*k2/2,t+h/2);k4=self.rhs(y+h*k3,t+h)
  return y+h*(k1+2*k2+2*k3+k4)/6
 def fields(self,y,tau):
  out={'tau':np.array(tau),'time_s':np.array(tau*L0/self.eos.c0),'c0_m_s':np.array(self.eos.c0)}
  raw=self.views(y);yy=self.views(self.project(y.copy(),tau));pressure=[];flow=[]
  for i,(u,N,dx,A) in enumerate(zip(yy,self.N,self.dx,self.A)):
   p,c=self.eos.properties(u[0],u[1]);q=(u[0]+u[1])/2;rho=self.eos.rho(p);M=A*q
   if not np.all(np.isfinite(p)):raise FloatingPointError('Pressure outside EOS table or instability')
   self.p_lo=min(self.p_lo,float(min(p)));self.p_hi=max(self.p_hi,float(max(p)));self.max_mach=max(self.max_mach,float(max(abs(q/rho/c))))
   praw,_=self.eos.properties(raw[i][0],raw[i][1]);mraw=A*(raw[i][0]+raw[i][1])/2
   self.max_raw_boundary_pressure_mismatch=max(self.max_raw_boundary_pressure_mismatch,float(max(abs(praw[[0,-1]]-p[[0,-1]]))))
   out[f'x_{i}']=np.arange(N+1)*dx;out[f'p_{i}']=p;out[f'M_{i}']=M;out[f'p_native_{i}']=praw;out[f'M_native_{i}']=mraw;pressure.append(p);flow.append(M)
  for node,ends in enumerate(self.conn):
   self.max_head_jump=max(self.max_head_jump,max(pressure[e][j] for e,j,_ in ends)-min(pressure[e][j] for e,j,_ in ends))
   if node not in self.top['pressure_nodes']:self.max_junction=max(self.max_junction,abs(sum(orient*flow[e][j] for e,j,orient in ends)))
  return out

def run(fluid,topology,m,cfl,tau_end=8.,friction=DARCY_F):
 source_hash=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
 net=Network(fluid,topology,m,friction);y=np.zeros((2,net.nvars));net.project(y,0.)
 # Conservative speed bound over the declared EOS range prevents changing dt.
 p=np.linspace(3e6,8e6,10001);ratio=float(np.max(1/np.sqrt(net.eos.chi(p))))/net.eos.c0
 per=math.ceil(2*ratio*L0/(cfl*min(net.dx)));h=2/per
 nt=round(tau_end/h);snap=[round(t/h) for t in [2.,4.,6.,8.] if t<=tau_end+1e-12]
 tag=f'{fluid}_{topology}_m{m}_cfl{cfl:g}_tau{tau_end:g}'
 if friction!=DARCY_F:tag+=f'_f{friction:g}'
 out=D/'runs'/tag;out.mkdir(parents=True,exist_ok=True)
 start=time.monotonic()
 for i in range(nt):
  y=net.step(y,i*h,h)
  if i+1 in snap or i+1==nt:
   ff=net.fields(y,(i+1)*h);np.savez_compressed(out/f'fields_tau{float(ff["tau"]):g}.npz',**ff)
   print(tag,'tau',float(ff['tau']), 'range',net.p_lo,net.p_hi,flush=True)
 elapsed=time.monotonic()-start
 final=net.fields(y,nt*h)
 meta={'fluid':fluid,'topology':topology,'method':'Riemann-invariant MOL, SBP(4,2) nodal derivative, classical RK4, weak characteristic SAT at every stage; numerical endpoint trace reconstruction on output copy only',
       'm':m,'N':net.N,'cfl_limit':cfl,'dtau':h,'steps':nt,'final_tau':nt*h,'elapsed_s_not_benchmark':elapsed,
       'pressure_min':net.p_lo,'pressure_max':net.p_hi,'max_mach_at_snapshots':net.max_mach,'max_junction_mass_residual':net.max_junction,
       'max_common_pressure_difference':net.max_head_jump,'max_native_boundary_pressure_mismatch_Pa':net.max_raw_boundary_pressure_mismatch,'eos_table':net.eos.path,'eos_table_sha256':hashlib.sha256(Path(net.eos.path).read_bytes()).hexdigest(),
       'reference_script_sha256':source_hash,'topology_data':net.top,
       'fixed_Darcy_f':net.friction,'pipe_efficiency':1.,'source':'both w+ and w- receive -f*q*abs(q)/(2*D*rho(p)), q=M/A; no gravity',
       'pressure_min_all_RK_stages_Pa':net.stage_pressure_min,'pressure_max_all_RK_stages_Pa':net.stage_pressure_max,'wave_speed_max_all_RK_stages_m_s':net.stage_speed_max,
       'max_mach_all_RK_stages':net.stage_mach_max,'max_actual_CFL_all_RK_stages':net.stage_speed_max*h*L0/(net.eos.c0*min(net.dx)),
       'max_source_decay_rate_times_dt':net.stage_source_rate_max*h,'RK_stages_checked':net.stage_count,
       'initial':'p0=5MPa,M=0','boundary':'B0 p=5MPa+1MPa sin^6(pi*tau/2) for0<tau<2; other pressure ends5MPa','snapshots_tau':[2,4,6,8]}
 if source_hash!=hashlib.sha256(Path(__file__).read_bytes()).hexdigest():raise RuntimeError('Source changed during run; refusing ambiguous provenance')
 if net.stage_pressure_min<3e6 or net.stage_pressure_max>8e6:raise RuntimeError('Stage pressure left wave-speed bounding interval')
 (out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(meta),flush=True)
 return out

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('fluid',choices=['ng','h2']);ap.add_argument('topology',choices=list(TOPO));ap.add_argument('m',type=int);ap.add_argument('--cfl',type=float,default=.4);ap.add_argument('--tau',type=float,default=8.)
 ap.add_argument('--friction',type=float,default=DARCY_F)
 a=ap.parse_args();run(a.fluid,a.topology,a.m,a.cfl,a.tau,a.friction)
