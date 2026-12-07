"""Independent local consistency diagnostic of unchanged crossed PRC source.
Dimensionless periodic PDE: p_t+q_x=0, q_t+p_x+gamma*q*abs(q)/p=0.
Analytic affine EOS rho=p, chi=1; no junctions, no EOS knots, no reversal.
Reference: Fourier collocation + DOP853; doubled reference is checked.
The diagnostic evaluates the literal characteristic residual, not a modified solver.
"""
from pathlib import Path
import numpy as np,json,math
from scipy.integrate import solve_ivp
D=Path(__file__).resolve().parent
Ns=[16,32,64,128,256]
CFLs=[.5,1.,2.,4.]
times=sorted({c/N for c in CFLs for N in Ns})
def reference(n,gamma,step):
 x=np.arange(n)/n;k=2j*np.pi*np.fft.fftfreq(n,d=1/n)
 y0=np.r_[5+.05*np.cos(2*np.pi*x),.2+.03*np.sin(2*np.pi*x)]
 def rhs(t,y):
  p,q=y.reshape(2,n);dp=np.fft.ifft(k*np.fft.fft(p)).real;dq=np.fft.ifft(k*np.fft.fft(q)).real
  return np.r_[-dq,-dp-gamma*q*abs(q)/p]
 sol=solve_ivp(rhs,[0,max(times)],y0,method='DOP853',rtol=2e-12,atol=2e-13,t_eval=times,max_step=step/n)
 assert sol.success
 return y0.reshape(2,n),dict(zip(times,sol.y.T.reshape(len(times),2,n))),sol.nfev
rows=[];quality=[]
for gamma in [0.,5.]:
 o,a,nf=reference(512,gamma,.35);of,b,nff=reference(1024,gamma,.175)
 change=max(float(np.max(abs(a[t]-b[t][:,::2]))) for t in times)
 quality.append(dict(gamma=gamma,max_reference_change=change,nfev=nf,nfev_fine=nff,min_flow=min(float(z[1].min()) for z in b.values())))
 for cfl in CFLs:
  previous=None
  for n in Ns:
   h=1/n;dt=cfl*h;p0,q0=of[:,::1024//n];p1,q1=b[dt][:,::1024//n]
   # [j,j+1] cell, with periodic right neighbor.
   r=lambda a:np.roll(a,-1)
   s0=gamma*q0*abs(q0)/p0;s1=gamma*q1*abs(q1)/p1
   k=.5*(dt/h+h/dt);ell=.5*(dt/h-h/dt)
   rp=(r(q1)-q0)+.5*dt*(r(s1)+s0)+k*(r(p1)-p0)-ell*(p1-r(p0))
   rm=(q1-r(q0))+.5*dt*(s1+r(s0))-k*(p1-r(p0))+ell*(r(p1)-p0)
   momentum=(rp+rm)/(2*dt);continuity=(rp-rm)/(2*h)
   cross=.25*dt*((r(s1)-s1)-(r(s0)-s0))/h
   row=dict(gamma=gamma,cfl=cfl,N=n,dt=dt,characteristic_max=float(max(abs(rp).max(),abs(rm).max())),momentum_residual_max=float(abs(momentum).max()),continuity_residual_max=float(abs(continuity).max()),crossed_source_term_max=float(abs(cross).max()))
   if previous:
    for key in ['characteristic_max','momentum_residual_max','continuity_residual_max','crossed_source_term_max']:
     row[key+'_order']=math.log2(previous[key]/row[key]) if row[key]>0 and previous[key]>0 else None
   previous=row;rows.append(row)
(D/'local_residual.json').write_text(json.dumps(dict(definition=__doc__,quality=quality,rows=rows),indent=2)+'\n')
for row in rows:
 if row['N']==256:print('finest',row,flush=True)
print('quality',quality,flush=True)
