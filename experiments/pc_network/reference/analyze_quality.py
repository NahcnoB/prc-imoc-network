"""Reference convergence, source/pressure-range diagnostics and PC sensitivity.
All norms use exact coincident nodal values and length-weighted trapezoidal RMS.
"""
from pathlib import Path
import json,math
import numpy as np
D=Path(__file__).resolve().parent;TAUS=[2,4,6,8]
def fields(fluid,top,m,cfl=.4):
 folder=D/'runs'/f'{fluid}_{top}_m{m}_cfl{cfl:g}_tau8'
 if not (folder/'metadata.json').exists():return None
 return {t:np.load(folder/f'fields_tau{t}.npz') for t in TAUS}
def diff(a,b,top):
 rows=[]
 for t in TAUS:
  sums={'p':0.,'M':0.};maxes={'p':0.,'M':0.};length=0
  for e in range(3 if top=='star' else 6):
   x=a[t][f'x_{e}'];xf=b[t][f'x_{e}'];ratio=(len(xf)-1)//(len(x)-1)
   assert ratio>=1 and len(xf)-1==ratio*(len(x)-1)
   assert np.max(abs(x-xf[::ratio]))<1e-9
   w=np.full(len(x),x[1]-x[0]);w[[0,-1]]*=.5;length+=sum(w)
   for v in ['p','M']:
    z=a[t][f'{v}_{e}']-b[t][f'{v}_{e}'][::ratio]
    sums[v]+=float(np.dot(w,z*z));maxes[v]=max(maxes[v],float(abs(z).max()))
  rows.append({'tau':t,**{v+'_rms':float(np.sqrt(sums[v]/length)) for v in ['p','M']},**{v+'_max':maxes[v] for v in ['p','M']}})
 pooled={k:float(np.sqrt(np.mean([row[k]**2 for row in rows]))) if k.endswith('_rms') else max(row[k] for row in rows) for k in rows[0] if k!='tau'}
 return {'pooled':pooled,'per_time':rows}
def main():
 data={'spatial':[],'time_halving':[],'metadata':[]}
 for f in ['ng','h2']:
  for top in ['star','loop']:
   cache={m:fields(f,top,m) for m in [16,32,64,128,256]};previous=None
   for m in [16,32,64,128]:
    if cache[m] is None or cache[2*m] is None:continue
    r={'fluid':f,'topology':top,'coarse_m':m,'fine_m':2*m,**diff(cache[m],cache[2*m],top)}
    if previous:r['order']={k:math.log2(previous['pooled'][k]/r['pooled'][k]) for k in r['pooled']}
    data['spatial'].append(r);previous=r;print(f,top,m,2*m,r['pooled'],r.get('order'),flush=True)
   for m in [32,64,128,256]:
    fine=fields(f,top,m,.2)
    if fine is not None and cache[m] is not None:data['time_halving'].append({'fluid':f,'topology':top,'m':m,**diff(cache[m],fine,top)})
   for m in [16,32,64,128,256]:
    p=D/'runs'/f'{f}_{top}_m{m}_cfl0.4_tau8'/'metadata.json'
    if p.exists():data['metadata'].append(json.loads(p.read_text()))
 (D/'reference_quality.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':main()
