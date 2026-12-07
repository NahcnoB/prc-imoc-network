from pathlib import Path
import json,numpy as np,math,hashlib
D=Path(__file__).resolve().parent
metrics=['p_rms_pa','p_max_pa','M_rms_kg_s','M_max_kg_s']
def norms(arr,base):
 p2=m2=total=0.;pm=mm=0.
 for e,(ep,em) in enumerate(arr):
  x=base[f'x_{e}'];w=np.full(len(x),x[1]-x[0]);w[[0,-1]]/=2
  p2+=sum(w*ep*ep);m2+=sum(w*em*em);total+=sum(w);pm=max(pm,max(abs(ep)));mm=max(mm,max(abs(em)))
 return dict(zip(metrics,[float(np.sqrt(p2/total)),float(pm),float(np.sqrt(m2/total)),float(mm)]))
quality={'selected_reference_policy':'Raw finest SAT reference; Richardson candidate is not adopted.','raw_refinement':[],'time_halving':[],'gradients':[]}
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  n=3 if top=='star' else 6
  directories={m:D/'runs'/f'{fluid}_{top}_m{m}_cfl0.4_tau8' for m in [8,16,32,64,128,256]}
  def ready(m):return (directories[m]/'metadata.json').exists()
  for m in [8,16,32,64,128,256]:
   if not ready(m):continue
   pg=mg=pgg=0.
   for tau in [2,4,6,8]:
    f=np.load(directories[m]/f'fields_tau{tau}.npz')
    for e in range(n):
     dx=f[f'x_{e}'][1]-f[f'x_{e}'][0];pg=max(pg,max(abs(np.diff(f[f'p_{e}'])/dx)));mg=max(mg,max(abs(np.diff(f[f'M_{e}'])/dx)));pgg=max(pgg,max(abs(np.diff(f[f'p_{e}'],n=2)/dx**2)))
   quality['gradients'].append(dict(fluid=fluid,topology=top,m=m,max_dpdx_Pa_m=float(pg),max_dMdx_kg_s_m=float(mg),max_d2pdx2_Pa_m2=float(pgg)))
  for lo,hi in [(8,16),(16,32),(32,64),(64,128),(128,256)]:
   if not ready(lo) or not ready(hi):continue
   for tau in [2,4,6,8]:
    a=np.load(directories[lo]/f'fields_tau{tau}.npz');b=np.load(directories[hi]/f'fields_tau{tau}.npz')
    diff=[(a[f'p_{e}']-b[f'p_{e}'][::2],a[f'M_{e}']-b[f'M_{e}'][::2]) for e in range(n)]
    quality['raw_refinement'].append(dict(fluid=fluid,topology=top,coarse_m=lo,fine_m=hi,tau=tau,**norms(diff,a)))
  ht=D/'runs'/f'{fluid}_{top}_m64_cfl0.2_tau8'
  if ready(64) and (ht/'metadata.json').exists():
   for tau in [2,4,6,8]:
    a=np.load(directories[64]/f'fields_tau{tau}.npz');b=np.load(ht/f'fields_tau{tau}.npz')
    quality['time_halving'].append(dict(fluid=fluid,topology=top,m=64,tau=tau,**norms([(a[f'p_{e}']-b[f'p_{e}'],a[f'M_{e}']-b[f'M_{e}']) for e in range(n)],a)))
# Maxima over the four fixed observation times (not all-time maxima).
for name in ['raw_refinement','time_halving']:
 grouped={}
 for r in quality[name]:
  key=(r['fluid'],r['topology'],r.get('coarse_m',r.get('m',None)),r.get('fine_m',None))
  if key not in grouped:grouped[key]={k:v for k,v in r.items() if k!='tau'}
  else:
   for k in metrics:grouped[key][k]=max(grouped[key][k],r[k])
 quality[name+'_max_four_snapshots']=list(grouped.values())
(D/'reference_quality.json').write_text(json.dumps(quality,indent=2)+'\n')
for name in ['raw_refinement_max_four_snapshots','time_halving_max_four_snapshots']:
 print(name)
 for row in quality[name]:print(row)
