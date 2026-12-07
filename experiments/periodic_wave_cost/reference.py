from pathlib import Path
import numpy as np,math,json,time,argparse
from scipy.interpolate import PchipInterpolator
D=Path(__file__).resolve().parent
class EOS:
 def __init__(self,name):
  self.name=name
  if name=='ideal':self.c0=400.;return
  table=np.loadtxt(D/(name+'.csv'),delimiter=',',skiprows=1)
  self.rho=PchipInterpolator(table[:,0],table[:,1],extrapolate=False)
  self.chi=self.rho.derivative();self.guess=PchipInterpolator(table[:,1],table[:,0],extrapolate=False)
  self.c0=float(1/np.sqrt(self.chi(5e6)))
 def density(self,p):return p/(400.**2) if self.name=='ideal' else self.rho(p)
 def pressure(self,r):
  if self.name=='ideal':return r*400.**2
  p=self.guess(r)
  for _ in range(2):p-=(self.rho(p)-r)/self.chi(p)
  return p

def solve(name,amp,N,cfl,fraction=.25,T_override=None):
 eos=EOS(name);L=1000.;p0=5e6;T=L*fraction/eos.c0 if T_override is None else T_override;x=np.arange(N)*L/N
 initial_p=p0+amp*np.cos(2*np.pi*x/L);r=eos.density(initial_p);q=np.zeros(N)
 # Stability scale includes the fastest EOS wave speed across the initial range.
 cmax=400 if name=='ideal' else float(np.sqrt(1/eos.chi(np.linspace(p0-1.2*amp,p0+1.2*amp,200))).max())
 steps=math.ceil(T*cmax*N/(L*cfl));dt=T/steps
 k=2*np.pi*np.fft.rfftfreq(N,d=L/N); keep=np.arange(len(k))<=N//3
 def rhs(y):
  flux=np.array([y[1],eos.pressure(y[0])]);f=np.fft.rfft(flux,axis=1);f[:,~keep]=0
  return np.fft.irfft(-1j*k*f,n=N,axis=1)
 y=np.array([r,q]);start=time.monotonic()
 for _ in range(steps):
  a=rhs(y);b=rhs(y+dt*a/2);c=rhs(y+dt*b/2);d=rhs(y+dt*c);y+=dt*(a+2*b+2*c+d)/6
 p=eos.pressure(y[0]);out=D/'reference';out.mkdir(exist_ok=True)
 tag=f'{name}_a{amp:g}_N{N}_cfl{cfl:g}'+(f'_frac{fraction:g}' if fraction!=.25 else '')+(f'_T{T:.17g}' if T_override is not None else '')
 np.savez(out/(tag+'.npz'),x=x,p=p,q=y[1],rho=y[0],initial_p=initial_p,T=T,dt=dt,c0=eos.c0)
 meta={'name':name,'amplitude_pa':amp,'N':N,'cfl':cfl,'steps':steps,'T':T,'dt':dt,'c0':eos.c0,'elapsed_s_not_benchmark':time.monotonic()-start,'mass_mean_change_kg_m3':float(np.mean(y[0])-np.mean(r)),'pressure_eos_inversion_residual':float(np.max(abs(eos.density(p)-y[0]))),'rho_min':float(y[0].min()),'p_min':float(p.min()),'p_max':float(p.max()),'high_wavenumber_fraction':float(np.linalg.norm(np.fft.rfft(p-p0)[N//4:])/np.linalg.norm(np.fft.rfft(p-p0)[1:]))}
 if name=='ideal':
  exactp=p0+amp*np.cos(2*np.pi*x/L)*np.cos(2*np.pi*400*T/L);exactq=amp/400*np.sin(2*np.pi*x/L)*np.sin(2*np.pi*400*T/L)
  meta.update(pressure_exact_rms_pa=float(np.sqrt(np.mean((p-exactp)**2))),q_exact_rms=float(np.sqrt(np.mean((y[1]-exactq)**2))))
 (out/(tag+'.json')).write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(meta),flush=True)
if __name__=='__main__':
 import sys;solve(sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]) if len(sys.argv)>5 else .25)
