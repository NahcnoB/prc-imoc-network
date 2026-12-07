"""Independent direct nodal comparison; saves only new audit files."""
from pathlib import Path
import numpy as np,json,csv,math,runpy
D=Path(__file__).resolve().parent
s=runpy.run_path(str(D/'audit_network_results.py'))
W=s['W'];norm=s['norm'];load=s['load'];ready=s['ready'];TAU=s['TAU']
def ref(f,t,m):
 p=W/'reference/runs'/f'{f}_{t}_m{m}_cfl0.4_tau8'
 try:meta=json.loads((p/'metadata.json').read_text())
 except (FileNotFoundError,json.JSONDecodeError):return None
 fields={}
 for tau in TAU:
  z=np.load(p/f'fields_tau{tau:g}.npz')
  fields[tau]=[{'x':z[f'x_{i}'],'p':z[f'p_{i}'],'M':z[f'M_{i}']} for i in range(3 if t=='star' else 6)]
 return fields,meta
rows=[];sensitivity=[]
for f in ['ng','h2']:
 for t in ['star','loop']:
  rr={m:ref(f,t,m) for m in [64,128,256]};rm=max(m for m in rr if rr[m])
  fields,meta=rr[rm]
  for c in [.5,1.,2.,4.]:
   prev=None
   for m in [1,2,4,8,16,32,64,128,256]:
    if m>rm:continue
    path=W/'runs'/f'{f}_{t}_pc_m{m}_cfl{c:g}'
    if not ready(path):continue
    a,g=load(path);n=norm(a,fields,g)
    row={'fluid':f,'topology':t,'nominal_CFL':c,'m':m,'reference_m':rm,**n}
    if prev:row['order']={k:math.log2(prev['pooled'][k]/row['pooled'][k]) for k in row['pooled']}
    rows.append(row);prev=row
    if m<=rm//2 and rr[rm//2]:
     # Compare coarse-reference and fine-reference values sampled on the PC points.
     # This is a raw reference-grid change, not a rigorous absolute error bound.
     coarse_ref={tau:[{v:z[v][::(rm//2//m)] for v in ['x','p','M']} for z in rr[rm//2][0][tau]] for tau in TAU}
     nref=norm(coarse_ref,fields,g)
     sensitivity.append({'fluid':f,'topology':t,'nominal_CFL':c,'m':m,'reference_pair':[rm//2,rm], 'reference_grid_change':nref['pooled'],'ratio_to_PC_error':{k:nref['pooled'][k]/row['pooled'][k] for k in row['pooled']}})
last=[]
for f in ['ng','h2']:
 for t in ['star','loop']:
  for c in [.5,1.,2.,4.]:
   r=[r for r in rows if (r['fluid'],r['topology'],r['nominal_CFL'])==(f,t,c)]
   if r:last.append(r[-1])
report={'definition':'Length-weighted trapezoidal nodal RMS and sampled maximum at tau 2,4,6,8; exact nested point comparison. Reference output boundary traces are reconstructed on a copy; native evolved traces are retained in source NPZ. Reference sensitivity is raw two-grid change, not certified error bound.','rows':rows,'last_completed_comparisons':last,'reference_sensitivity_on_PC_points':sensitivity}
(D/'network_reference_audit.json').write_text(json.dumps(report,indent=2)+'\n')
for r in last:print('REFERENCE',r['fluid'],r['topology'],r['nominal_CFL'],r['m'],r['reference_m'],{k:round(v,4) for k,v in r.get('order',{}).items()},flush=True)
