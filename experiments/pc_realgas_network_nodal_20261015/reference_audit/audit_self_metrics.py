"""Read completed runs only; independently recompute nested nodal differences.
Does not replace the parent campaign's metrics or source files.
"""
from pathlib import Path
import csv,json,math,sys
import numpy as np
W=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(W));import analyze as production
D=W/'reference_audit'
cache={}
def load(folder):
    if folder not in cache:cache[folder]=production.read_run(folder)
    return cache[folder]
def independent_error(a,b,pipes):
    # Direct trapezoidal weights, rather than production's sum-minus-endpoints form.
    per=[]
    for t in production.taus:
        row={'tau':t};total=sum(float(p['length_m']) for p in pipes)
        for v in ('p','M'):
            squares=0.;largest=0.;junction=0.
            for aa,bb,p in zip(a[t],b[t],pipes):
                ratio=(len(bb['x'])-1)//(len(aa['x'])-1)
                assert ratio>=1 and (len(aa['x'])-1)*ratio==len(bb['x'])-1
                assert np.max(abs(aa['x']-bb['x'][::ratio]))<1e-7
                diff=aa[v]-bb[v][::ratio]
                weights=np.full(len(diff),float(p['dx_m']));weights[[0,-1]]*=.5
                squares+=float(np.dot(weights,diff*diff));largest=max(largest,float(abs(diff).max()))
                for j,node in ((0,p['start']),(-1,p['end'])):
                    if node.startswith('J'):junction=max(junction,float(abs(diff[j])))
            row[v+'_rms']=math.sqrt(squares/total);row[v+'_max']=largest;row[v+'_junction_max']=junction
        per.append(row)
    return {'pooled':{k:math.sqrt(sum(r[k]**2 for r in per)/len(per)) if k.endswith('_rms') else max(r[k] for r in per) for k in per[0] if k!='tau'},'per_time':per}
rows=[];max_rel_formula=0
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  for cfl in [.5,1,2,4]:
   previous=None
   for m in [1,2,4,8,16,32,64,128,256]:
    d=W/'runs'/f'{fluid}_{top}_pc_m{m}_cfl{cfl:g}';d2=W/'runs'/f'{fluid}_{top}_pc_m{2*m}_cfl{cfl:g}'
    if not (d/'run.json').exists() or not (d2/'run.json').exists():continue
    try:meta=json.loads((d/'run.json').read_text());meta2=json.loads((d2/'run.json').read_text())
    except json.JSONDecodeError:continue
    a,pipes=load(d);b,_=load(d2);e=independent_error(a,b,pipes);old=production.error(a,b,pipes)
    max_rel_formula=max(max_rel_formula,max(abs(e['pooled'][k]-old['pooled'][k])/max(abs(e['pooled'][k]),1e-100) for k in e['pooled']))
    row={'fluid':fluid,'topology':top,'cfl':cfl,'m_coarse':m,'m_fine':2*m,'dx_coarse':100/m,'dx_fine':50/m,**e}
    if previous:
      ratio=m/previous['m_coarse'];assert ratio==2,'Nonadjacent completed refinement pairs require log(ratio), not unconditional log(2).'
      row['order']={k:math.log(previous['pooled'][k]/e['pooled'][k],ratio) for k in e['pooled']}
    rows.append(row);previous=row
   if previous:print(fluid,top,cfl,previous['m_coarse'],{k:round(v,5) for k,v in previous.get('order',{}).items()},flush=True)
result={'norm':'Trapezoidal length-weighted nodal RMS pooled equally across tau=2,4,6,8; maximum over all sampled pipe nodes and those four times. Junction norm separately includes incident mass-flow traces.','max_relative_difference_from_parent_norm_formula':max_rel_formula,'rows':rows}
(D/'self_metrics_audit.json').write_text(json.dumps(result,indent=2)+'\n')
summary=[]
for r in rows:
    key=(r['fluid'],r['topology'],r['cfl'])
    if r is not next(x for x in reversed(rows) if (x['fluid'],x['topology'],x['cfl'])==key):continue
    summary.append({k:r[k] for k in ['fluid','topology','cfl','m_coarse','m_fine']}|r['pooled']|{'order_'+k:v for k,v in r.get('order',{}).items()})
with (D/'self_metrics_last_pairs.csv').open('w') as f:
    out=csv.DictWriter(f,fieldnames=list(summary[0]));out.writeheader();out.writerows(summary)
print('max norm formula difference',max_rel_formula)
