"""Recompute the friction evidence from this bundle's raw fields.
Source-free rows are checked against the preserved, hash-traceable summary only.
Full source-free raw re-audit requires the separate linked bundle.
"""
from pathlib import Path
import json,math,numpy as np
from analyze import read_run,read_reference,error
D=Path(__file__).resolve().parent;F=json.loads((D/'final_results.json').read_text());K=['p_rms','p_max','M_rms','M_max'];count=0;max_abs=0.
def close(a,b):
 global count,max_abs
 diff=abs(a-b);max_abs=max(max_abs,diff);count+=1
 assert diff<1e-11 or diff/max(abs(b),1e-300)<2e-12,(a,b)
for r in F['rows']:
 assert r['friction']==.01
 states=[];geom=[]
 for m in r['m_triple']:
  a,g=read_run(D/'runs'/f"{r['fluid']}_{r['topology']}_pc_m{m}_cfl{r['cfl']:g}");states.append(a);geom.append(g)
 e0=error(states[0],states[1],geom[0])['pooled'];e1=error(states[1],states[2],geom[1])['pooled']
 for k in K:close(r['order'][k],math.log2(e0[k]/e1[k]))
for r in F['reference_rows']:
 if r['friction']!=.01:continue
 refs={m:read_reference(r['fluid'],r['topology'],m) for m in [128,256]};errors=[]
 for m in r['m_pair']:
  a,g=read_run(D/'runs'/f"{r['fluid']}_{r['topology']}_pc_m{m}_cfl{r['cfl']:g}");errors.append(error(a,refs[256],g)['pooled'])
 for k in K:
  close(r['errors'][0][k],errors[0][k]);close(r['errors'][1][k],errors[1][k]);close(r['order'][k],math.log2(errors[0][k]/errors[1][k]))
 sampled={t:[{k:b[k][::(128//r['m_pair'][1])] for k in ['x','p','M']} for b in refs[128][t]] for t in a}
 change=error(sampled,refs[256],g)['pooled']
 for k in K:close(r['reference_change_fraction'][k],change[k]/errors[1][k])
s=json.loads((D/'sourcefree_summary/paired_summary.json').read_text())
assert F['sourcefree_self_rows']==s['self_rows']
assert [r for r in F['reference_rows'] if r['friction']==0.]==s['reference_rows']
obj={'status':'PASS','friction_raw_scalar_checks':count,'max_abs_difference_mixed_units':max_abs,'sourcefree_summary_consistency':True,'sourcefree_raw_rechecked_here':False}
(D/'result_reproduction_check.json').write_text(json.dumps(obj,indent=2)+'\n');print(obj)
