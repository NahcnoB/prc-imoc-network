from pathlib import Path
import importlib.util,json,hashlib
import numpy as np
from numpy.polynomial.legendre import leggauss
from reference import EOS,sbp42,H,D
out={'sbp_operator':[],'EOS_primitive':[],'snapshot_gradients':[]}
for N in [16,32,64]:
 deriv=sbp42(np.eye(N+1),1.).T
 weights=np.ones(N+1);weights[:4]=np.array([17,59,43,49])/48;weights[-4:]=weights[:4][::-1]
 boundary=np.zeros((N+1,N+1));boundary[0,0]=-1;boundary[-1,-1]=1
 residual=weights[:,None]*deriv+deriv.T*weights[None,:]-boundary
 # Homogeneous incoming characteristic at left: principal outflow operator.
 ev=np.linalg.eigvals(-deriv[1:,1:])
 out['sbp_operator'].append({'N':N,'max_SBP_residual':float(np.max(abs(residual))),'maximum_advection_real_eigenvalue':float(max(ev.real))})
rng=np.random.default_rng(1501015);z,w=leggauss(16)
for fluid in ['ng','h2']:
 e=EOS(H/f'{fluid}_eos.csv');p=rng.uniform(3e6,8e6,10000)
 j=np.searchsorted(e.phi.x,p)-1;left=e.phi.x[j];half=(p-left)/2;mid=(p+left)/2
 direct=e.phi(left)+half*np.sum(np.sqrt(e.chi(mid[:,None]+half[:,None]*z))*w,axis=1)
 phierr=e.phi(p)-direct;inv=e.pressure(e.phi(p))
 out['EOS_primitive'].append({'fluid':fluid,'random_points':len(p),'max_phi_interpolation_error_kg_m2_s':float(max(abs(phierr))),
  'max_primitive_equivalent_pressure_error_Pa':float(max(abs(phierr)/np.sqrt(e.chi(p)))),'max_pressure_inverse_error_Pa':float(max(abs(inv-p)))})
for folder in sorted((D/'runs').glob('*')):
 mp=folder/'metadata.json'
 if not mp.exists():continue
 meta=json.loads(mp.read_text())
 for f in sorted(folder.glob('fields_tau*.npz')):
  d=np.load(f);count=len(meta['N'])
  for i in range(count):
   dx=float(d[f'x_{i}'][1]-d[f'x_{i}'][0]);p=d[f'p_{i}'];M=d[f'M_{i}']
   out['snapshot_gradients'].append({'fluid':meta['fluid'],'topology':meta['topology'],'m':meta['m'],'cfl':meta['cfl_limit'],'tau':float(d['tau']),'pipe':i,
     'max_pressure_gradient_Pa_m':float(np.max(abs(np.diff(p)/dx))),'max_mass_flow_gradient_kg_s_m':float(np.max(abs(np.diff(M)/dx))),
     'max_pressure_second_difference_Pa_m2':float(np.max(abs(np.diff(p,n=2)/dx**2)))})
(D/'assurance.json').write_text(json.dumps(out,indent=2)+'\n')
print('SBP',out['sbp_operator']);print('EOS',out['EOS_primitive'])
