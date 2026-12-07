from pathlib import Path
import numpy as np,json,math,time,sys,importlib.util
D=Path(__file__).resolve().parent;OLD=D
spec=importlib.util.spec_from_file_location('frozen_reference',OLD/'reference.py');ref=importlib.util.module_from_spec(spec);spec.loader.exec_module(ref)
def solve(N=4096,cfl=.2):
 m=json.loads((D/'reference_plan.json').read_text());targets=np.array(m['reference_times']);L=m['L'];eos=ref.EOS('heos');x=np.arange(N)*L/N;rho0=eos.density(m['p0']+m['amplitude']*np.cos(2*np.pi*x/L));y=np.array([rho0,np.zeros(N)]);dtmax=L*cfl/(N*m['global_EOS_speed_bound'])
 k=2*np.pi*np.fft.rfftfreq(N,d=L/N);keep=np.arange(len(k))<=N//3
 def rhs(y):
  flux=np.array([y[1],eos.pressure(y[0])]);f=np.fft.rfft(flux,axis=1);f[:,~keep]=0;return np.fft.irfft(-1j*k*f,n=N,axis=1)
 pressures=[];masses=[];steps=0;t=0.;start=time.monotonic()
 for target in targets:
  gap=target-t
  if gap>0:
   nt=max(1,math.ceil(gap/dtmax));dt=gap/nt
   for _ in range(nt):
    a=rhs(y);b=rhs(y+dt*a/2);c=rhs(y+dt*b/2);d=rhs(y+dt*c);y+=dt*(a+2*b+2*c+d)/6;steps+=1
   t=target
  pressures.append(eos.pressure(y[0])[::N//m['reference_nodes']]);masses.append(np.mean(y[0]))
 tag=f'reference_N{N}_cfl{cfl:g}';np.savez_compressed(D/(tag+'.npz'),times=targets,p=np.array(pressures),mean_rho=np.array(masses))
 meta=dict(N=N,cfl=cfl,steps=steps,snapshots=len(targets),elapsed_s_not_benchmark=time.monotonic()-start,max_density_mean_drift=float(np.max(abs(np.array(masses)-np.mean(rho0)))))
 (D/(tag+'.json')).write_text(json.dumps(meta,indent=2)+'\n');print(meta,flush=True)
if __name__=='__main__':solve(int(sys.argv[1]),float(sys.argv[2]))
