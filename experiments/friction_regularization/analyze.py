from pathlib import Path
import sys,math,json,csv
import numpy as np
D=Path(__file__).resolve().parent;BASE=D.parent.parent/'results/friction_regularization'
sys.path.insert(0,str(D.parent/'friction_diagnostics'))
from analyze_controls import errors
primary=[2.1,4.3,6.5,7.7];dense=[i/10 for i in range(1,81)]
summary=[]
for eps in [0,25]:
 grids=[m for m in [16,32,64,128,256,512] if (BASE/f'eps{eps}_m{m}/done.json').exists()]
 for timeset,taus in [('primary',primary),('dense',dense)]:
  differences=[]
  for m,m2 in zip(grids,grids[1:]):
   result=errors(BASE/f'eps{eps}_m{m}',BASE/f'eps{eps}_m{m2}',taus)
   differences.append({'grids':[m,m2],'difference':result})
  for lo,hi in zip(differences,differences[1:]):
   row={'eps_kg_s':eps,'timeset':timeset,'grids':lo['grids']+[hi['grids'][1]],'coarse':lo['difference'],'fine':hi['difference'],'orders':{k:math.log2(lo['difference']['pooled'][k]/hi['difference']['pooled'][k]) for k in hi['difference']['pooled']}}
   summary.append(row);print(eps,timeset,row['grids'],row['orders'],flush=True)
metadata=[]
for d in sorted(BASE.glob('eps*_m*')):
 if not (d/'done.json').exists():continue
 extrema=np.genfromtxt(d/'flow_extrema.csv',delimiter=',',names=True)
 metadata.append({'name':d.name,'min_M_allsteps':float(extrema['min_M'].min()),'max_M_allsteps':float(extrema['max_M'].max()),'run':json.loads((d/'run.json').read_text())})
(D/'results.json').write_text(json.dumps({'norms':'p,M at matched grid points; length-weighted RMS pooled over listed times and max over listed times. These are nested-grid solution differences, not local truncation errors or error to an exact solution.','results':summary,'metadata':metadata},indent=2)+'\n')
if (BASE/'frozen_m16').exists():
 check=errors(BASE/'frozen_m16',BASE/'eps0_m16',dense)
 (D/'zero_epsilon_invariance.json').write_text(json.dumps(check,indent=2)+'\n');print('eps0 vs original',check['pooled'])
