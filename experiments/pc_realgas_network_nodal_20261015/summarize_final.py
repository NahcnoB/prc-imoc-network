from pathlib import Path
import json,csv,math
import numpy as np
from analyze import read_run,read_reference,error
w=Path(__file__).resolve().parent
rows=[];sensitivity=[]
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  refs={m:read_reference(fluid,top,m) for m in [128,256]}
  for c in [.5,1,2,4]:
   last=32 if c<=1 else 128
   pair=[]
   for m in [last//2,last]:
    folder=w/'runs'/f'{fluid}_{top}_pc_m{m}_cfl{c:g}';a,p=read_run(folder)
    e=error(a,refs[256],p)
    pair.append(e)
   order={k:math.log2(pair[0]['pooled'][k]/pair[1]['pooled'][k]) for k in pair[0]['pooled']}
   row={'fluid':fluid,'topology':top,'cfl':c,'m_pair':[last//2,last],'errors':pair,'order':order}
   rows.append(row)
   # Reference sensitivity compared at exactly the candidate nodes when nested.
   if last<=128:
    sampled={t:[{k:b[k][::(len(b['x'])-1)//(len(aa['x'])-1)] for k in ['x','p','M']} for aa,b in zip(a[t],refs[128][t])] for t in a}
    sampled2={t:[{k:b[k][::(len(b['x'])-1)//(len(aa['x'])-1)] for k in ['x','p','M']} for aa,b in zip(a[t],refs[256][t])] for t in a}
    sens=error(sampled,sampled2,p)['pooled']
    sensitivity.append({'fluid':fluid,'topology':top,'cfl':c,'m':last,'difference_128_256':sens,'fraction_of_candidate_error':{k:sens[k]/pair[1]['pooled'][k] for k in sens}})
   else:
    # Sensitivity on the m128 common grid, compared with m256 error on same nodes.
    folder128=w/'runs'/f'{fluid}_{top}_pc_m128_cfl{c:g}';a128,p128=read_run(folder128)
    aa={t:[{k:v[k][::2] for k in ['x','p','M']} for v in a[t]] for t in a}
    sens=error(refs[128],refs[256],p128)['pooled']
    fine=error(aa,refs[256],p128)['pooled']
    sensitivity.append({'fluid':fluid,'topology':top,'cfl':c,'m':last,'sensitivity_grid_m':128,'difference_128_256':sens,'fraction_of_candidate_error':{k:sens[k]/fine[k] for k in sens}})
summary={'rows':rows,'reference_sensitivity':sensitivity}
keys=['p_rms','p_max','M_rms','M_max']
summary['global_order_range']=[min(r['order'][k] for r in rows for k in keys),max(r['order'][k] for r in rows for k in keys)]
summary['junction_order_range']=[min(r['order'][k] for r in rows for k in ['p_junction_max','M_junction_max']),max(r['order'][k] for r in rows for k in ['p_junction_max','M_junction_max'])]
summary['reference_sensitivity_global_max_fraction']=max(r['fraction_of_candidate_error'][k] for r in sensitivity for k in keys)
summary['reference_sensitivity_junction_max_fraction']=max(r['fraction_of_candidate_error'][k] for r in sensitivity for k in ['p_junction_max','M_junction_max'])
(w/'final_results.json').write_text(json.dumps(summary,indent=2)+'\n')
with (w/'final_orders.csv').open('w') as f:
 writer=csv.DictWriter(f,fieldnames=['fluid','topology','cfl','m_coarse','m_fine']+list(rows[0]['order']));writer.writeheader()
 for r in rows:writer.writerow({**{k:r[k] for k in ['fluid','topology','cfl']},'m_coarse':r['m_pair'][0],'m_fine':r['m_pair'][1],**r['order']})
print(json.dumps({k:v for k,v in summary.items() if k not in ['rows','reference_sensitivity']},indent=2))
for r in rows:print(r['fluid'],r['topology'],r['cfl'],r['m_pair'],*[f'{r["order"][k]:.5f}' for k in keys])
