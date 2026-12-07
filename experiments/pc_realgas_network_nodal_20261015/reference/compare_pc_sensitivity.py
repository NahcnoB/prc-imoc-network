from pathlib import Path
import numpy as np,json,re,csv
D=Path(__file__).resolve().parent;P=D.parent/'runs'
metrics=['p_rms_pa','p_max_pa','M_rms_kg_s','M_max_kg_s']
def norm(pes,mes,xs):
 p2=m2=den=pm=mm=0.
 for ep,em,x in zip(pes,mes,xs):
  w=np.full(len(x),x[1]-x[0]);w[[0,-1]]/=2;p2+=sum(w*ep*ep);m2+=sum(w*em*em);den+=sum(w);pm=max(pm,max(abs(ep)));mm=max(mm,max(abs(em)))
 return dict(zip(metrics,[float(np.sqrt(p2/den)),float(pm),float(np.sqrt(m2/den)),float(mm)]))
rows=[]
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  finaldir=D/'runs'/f'{fluid}_{top}_m256_cfl0.4_tau8';halfdir=D/'runs'/f'{fluid}_{top}_m128_cfl0.4_tau8'
  if not (finaldir/'metadata.json').exists() or not (halfdir/'metadata.json').exists():continue
  for m,cf in [(16,1),(32,1),(64,1),(32,.5),(64,2),(64,4),(128,2),(128,4)]:
   source=P/f'{fluid}_{top}_pc_m{m}_cfl{cf:g}'/'fields.csv'
   if not source.exists():continue
   a=np.genfromtxt(source,delimiter=',',names=True,dtype=None,encoding=None)
   for tau in [2,4,6,8]:
    fine=np.load(finaldir/f'fields_tau{tau}.npz');half=np.load(halfdir/f'fields_tau{tau}.npz');pe=[];me=[];pr=[];mr=[];xx=[]
    for e in range(3 if top=='star' else 6):
     vals=a[(np.isclose(a['tau'],tau))&(a['pipe']==f'P{e}')];xf=fine[f'x_{e}'][::256//m]
     if not np.allclose(vals['x_m'],xf,rtol=0,atol=1e-10):raise RuntimeError('Noncoincident comparison points')
     pf=fine[f'p_{e}'][::256//m];mf=fine[f'M_{e}'][::256//m];pc=half[f'p_{e}'][::128//m];mc=half[f'M_{e}'][::128//m]
     pe.append(vals['p_pa']-pf);me.append(vals['m_kg_s']-mf);pr.append(pc-pf);mr.append(mc-mf);xx.append(xf)
    err=norm(pe,me,xx);sens=norm(pr,mr,xx)
    row={'fluid':fluid,'topology':top,'PC_m':m,'PC_CFL':cf,'tau':tau,**err}
    row.update({'reference_change_'+k:v for k,v in sens.items()});row.update({'reference_change_percent_of_PC_'+k:100*sens[k]/err[k] for k in metrics});rows.append(row)
(D/'pc_reference_sensitivity.json').write_text(json.dumps(rows,indent=2)+'\n')
pooled=[]
for key in sorted(set((r['fluid'],r['topology'],r['PC_m'],r['PC_CFL']) for r in rows)):
 group=[r for r in rows if (r['fluid'],r['topology'],r['PC_m'],r['PC_CFL'])==key]
 result=dict(zip(['fluid','topology','PC_m','PC_CFL'],key));result['snapshots_tau']=[r['tau'] for r in group]
 for prefix in ['', 'reference_change_']:
  for k in metrics:
   values=[r[prefix+k] for r in group]
   result[prefix+k]=float(np.sqrt(np.mean(np.square(values)))) if '_rms_' in k else float(max(values))
 for k in metrics:result['reference_change_percent_of_PC_'+k]=100*result['reference_change_'+k]/result[k]
 pooled.append(result)
(D/'pc_reference_sensitivity_pooled_four_times.json').write_text(json.dumps(pooled,indent=2)+'\n')
if rows:
 with (D/'pc_reference_sensitivity.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 for fluid in ['ng','h2']:
  for top in ['star','loop']:
   for m in [16,32,64]:
    sel=[r for r in rows if (r['fluid'],r['topology'],r['PC_m'],r['PC_CFL'])==(fluid,top,m,1)]
    if not sel:continue
    print(fluid,top,m,'reference/PC maxpercent',max(r['reference_change_percent_of_PC_'+k] for r in sel for k in metrics),'pmaxerr',max(r['p_max_pa'] for r in sel))
