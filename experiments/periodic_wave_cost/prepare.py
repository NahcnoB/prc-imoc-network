from pathlib import Path
from fractions import Fraction
import numpy as np,json,math
from scipy.interpolate import PchipInterpolator
D=Path(__file__).resolve().parent
a=np.loadtxt(D/'heos.csv',delimiter=',',skiprows=1);rho=PchipInterpolator(a[:,0],a[:,1]);chi=rho.derivative();c0=float(1/np.sqrt(chi(5e6)));T=1000/(4*c0)
# Exact minima of each quadratic derivative polynomial on its tabulated interval.
h=np.diff(a[:,0]);b=rho.c;vals=[b[2],3*b[0]*h*h+2*b[1]*h+b[2]]
with np.errstate(divide='ignore',invalid='ignore'):vertex=-b[1]/(3*b[0])
inside=np.isfinite(vertex)&(vertex>0)&(vertex<h);vv=3*b[0][inside]*vertex[inside]**2+2*b[1][inside]*vertex[inside]+b[2][inside];minchi=min(float(v.min()) for v in vals+[vv] if v.size);cmax=math.sqrt(1/minchi)
# Exact same derivative minimization restricted to the initial physical range.
lo=np.maximum(0.,4e6-a[:-1,0]);hi=np.minimum(h,6e6-a[:-1,0]);valid=hi>=lo
pv=lambda z:3*b[0]*z*z+2*b[1]*z+b[2]
initial_vals=[pv(lo)[valid],pv(hi)[valid]];inside_initial=valid&np.isfinite(vertex)&(vertex>lo)&(vertex<hi)
initial_vals.append(pv(np.where(np.isfinite(vertex),vertex,0.))[inside_initial]);cmax_initial=math.sqrt(1/min(float(v.min()) for v in initial_vals if v.size));initial_margin_speed=1.01*cmax_initial
plan=[]
for N in [32,64,128,256,512]:
 for mode in ['FrozenFoot','SharedCellMidpoint','SharedCellPredictorCorrector']:
  for cfl in [.5,1,2,4,8]:
   nt=math.ceil(N/(4*cfl));plan.append(dict(mode=mode,N=N,steps=nt,dt=T/nt,cfl_target=cfl,cfl_mean=c0*(T/nt)/(1000/N),cfl_global=cmax*(T/nt)/(1000/N)))
 for safe in [.5,.9,1.]:
  nt=math.ceil(T*cmax*N/(1000*safe)*(1+1e-12));plan.append(dict(mode='MOC',N=N,steps=nt,dt=T/nt,cfl_target=safe,cfl_mean=c0*(T/nt)/(1000/N),cfl_global=cmax*(T/nt)/(1000/N)))
 nt=math.ceil(T*initial_margin_speed*N/1000*(1+1e-12));plan.append(dict(mode='MOC',N=N,steps=nt,dt=T/nt,cfl_target='initial_cmax_margin_1pct',cfl_mean=c0*(T/nt)/(1000/N),cfl_global=cmax*(T/nt)/(1000/N)))
for r in plan:r['tag']=f"{r['mode']}_N{r['N']}_s{r['steps']}"
fractions=sorted(set(Fraction(j,r['steps']) for r in plan for j in range(r['steps']+1))|{Fraction(j,63) for j in range(64)})
index={v:i for i,v in enumerate(fractions)}
for r in plan:r['reference_indices']=[index[Fraction(j,r['steps'])] for j in range(r['steps']+1)]
meta=dict(c0=c0,global_EOS_speed_bound=cmax,global_EOS_min_chi=minchi,initial_range_speed_bound=cmax_initial,initial_range_margin_speed=initial_margin_speed,T=T,L=1000,diameter=.5,p0=5e6,amplitude=1e6,spatial_probes=32,common_observation_count=64,common_reference_indices=[index[Fraction(j,63)] for j in range(64)],reference_fractions=[[v.numerator,v.denominator] for v in fractions],reference_times=[T*float(v) for v in fractions],reference_nodes=512,criterion_pressure_rms_pa=1000,criterion_pressure_max_pa=5000,criterion_mass_percent=.1)
(D/'plan.json').write_text(json.dumps(plan,indent=2)+'\n');(D/'reference_plan.json').write_text(json.dumps(meta,indent=2)+'\n');print(len(plan),len(fractions),'c0',c0,'cmax',cmax)
