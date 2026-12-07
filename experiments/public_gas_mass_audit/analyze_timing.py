from pathlib import Path
import json,csv,statistics,math
D=Path(__file__).resolve().parent;rows=list(csv.DictReader((D/'timing_raw.csv').open()));plan=json.loads((D/'timing_plan.json').read_text())
assert len(rows)==210
by={}
for r in rows:by.setdefault(r['name'],[]).append(r)
def stats(v):
 q=statistics.quantiles(v,n=4,method='inclusive');return dict(n=len(v),median=statistics.median(v),q1=q[0],q3=q[2],minimum=min(v),maximum=max(v))
summary=[]
for c in plan['configs']:
 rr=by[c['name']];assert len(rr)==30 and len(set(r['block'] for r in rr))==30
 wall=[float(r['integration_s']) for r in rr];cpu=[float(r['cpu_s']) for r in rr]
 row=dict(**c,integration_seconds=stats(wall),cpu_seconds=stats(cpu),wall_cpu_flags=sum(not (cc<=ww*1.05+.002 and ww<=cc*1.2+.005) for ww,cc in zip(wall,cpu)))
 if c['method']=='prc':
  moc={int(r['block']):float(r['integration_s']) for r in by[c['fluid']+'_moc']}
  row['paired_MOC_over_PRC']=stats([moc[int(r['block'])]/float(r['integration_s']) for r in rr])
 summary.append(row)
selected=[]
for fluid in ['ng','h2']:
 candidates=[r for r in summary if r['fluid']==fluid and r['method']=='prc'];winner=min(candidates,key=lambda r:r['integration_seconds']['median']);selected.append(winner)
(D/'timing_summary.json').write_text(json.dumps(dict(scope=plan['scope'],rows=summary,selected=selected,retained_measured_runs=len(rows),total_wall_cpu_flags=sum(r['wall_cpu_flags'] for r in summary)),indent=2)+'\n')
for r in summary:print(r['name'],'median[IQR]',r['integration_seconds'],'paired',r.get('paired_MOC_over_PRC'),'flags',r['wall_cpu_flags'])
