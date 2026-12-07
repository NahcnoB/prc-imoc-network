"""Independent read-only checks of EOS and constant-state network reference stability."""
from pathlib import Path
import hashlib, importlib.util, json
import numpy as np
D=Path(__file__).resolve().parent
SRC=D.parent/'reference'/'reference.py'
spec=importlib.util.spec_from_file_location('reference_audited',SRC)
r=importlib.util.module_from_spec(spec);spec.loader.exec_module(r)
results={'reference_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'sbp_stencil':[],'sat_spectrum':[]}
for N in range(6,12):
    Dx=r.sbp42(np.eye(N+1),1).T
    w=np.ones(N+1);w[:4]=[17/48,59/48,43/48,49/48];w[-4:]=w[:4][::-1]
    B=np.zeros((N+1,N+1));B[0,0]=-1;B[-1,-1]=1
    results['sbp_stencil'].append(dict(reaches=N,residual=float(np.max(abs(w[:,None]*Dx+Dx.T*w[None,:]-B)))))
for top in ['star','loop']:
  for m in [1,2,4]:
    try:net=r.Network('ng',top,m)
    except ValueError as exc:
      results['sat_spectrum'].append(dict(topology=top,m=m,status='inadmissible grid rejected',reason=str(exc)))
      continue
    n=int(net.nvars);mat=np.empty((2*n,2*n));weights=np.empty((2,n))
    for dx,A,nn,a,b in zip(net.dx,net.A,net.N,net.offset[:-1],net.offset[1:]):
      w=np.ones(nn+1);w[:4]=[17/48,59/48,43/48,49/48];w[-4:]=w[:4][::-1];weights[:,a:b]=A*dx*w
    for k in range(2*n):
      y=np.zeros((2,n));y.ravel()[k]=1;tar=net.project(y.copy(),3.);out=np.zeros_like(y)
      for u,g,d,dx in zip(net.views(y),net.views(tar),net.views(out),net.dx):
        z=r.sbp42(u,dx);d[0]=-1000*z[0];d[1]=1000*z[1]
        d[0,0]+=1000/(dx*17/48)*(g[0,0]-u[0,0]);d[1,-1]+=1000/(dx*17/48)*(g[1,-1]-u[1,-1])
      mat[:,k]=out.ravel()
    ev=np.linalg.eigvals(mat)
    sym=(weights.ravel()[:,None]*mat+mat.T*weights.ravel()[None,:])/2
    wev=np.linalg.eigvalsh(sym);z=ev*.4*.1/m
    rr=dict(topology=top,m=m,variables=2*n,min_reaches=min(net.N),max_eigen_real=float(ev.real.max()),max_weighted_energy_eigen=float(wev.max()),max_RK4_modulus_CFL04=float(abs(1+z+z*z/2+z**3/6+z**4/24).max()))
    print(rr,flush=True);results['sat_spectrum'].append(rr)
(D/'sat_spectrum.json').write_text(json.dumps(results,indent=2)+'\n')
