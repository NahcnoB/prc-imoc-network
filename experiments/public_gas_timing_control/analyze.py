"""Summarize all predeclared runs without changing configuration selection."""
from pathlib import Path
import csv, json, statistics, sys
D=Path(__file__).resolve().parent
if len(sys.argv)>1:
    assert sys.argv[1]=='local_output_session'
    D=D/sys.argv[1]
plan=json.loads((D/'timing_plan.json').read_text())
rows=list(csv.DictReader((D/'timing_raw.csv').open()))
assert len(rows)==plan['blocks']*len(plan['configs'])
def stats(v):
    q=statistics.quantiles(v,n=4,method='inclusive')
    return dict(n=len(v),median=statistics.median(v),q1=q[0],q3=q[2],minimum=min(v),maximum=max(v))
by={c['name']:sorted([r for r in rows if r['name']==c['name']],key=lambda r:int(r['block'])) for c in plan['configs']}
result=[]
for c in plan['configs']:
    rr=by[c['name']]
    assert [int(r['block']) for r in rr]==list(range(plan['blocks']))
    wall=[float(r['integration_s']) for r in rr]
    cpu=[float(r['cpu_s']) for r in rr]
    out=dict(**c,integration_seconds=stats(wall),cpu_seconds=stats(cpu),
             integration_seconds_per_step=stats([float(r['integration_s'])/int(r['steps']) for r in rr]),
             wall_cpu_flags=sum(not(cc<=ww*1.05+.002 and ww<=cc*1.2+.005) for ww,cc in zip(wall,cpu)))
    if c['method']=='prc':
        moc=by[c['fluid']+'_moc']
        ratios=[float(a['integration_s'])/float(b['integration_s']) for a,b in zip(moc,rr)]
        out['paired_MOC_over_PRC']=stats(ratios)
        out['paired_MOC_over_PRC_cpu']=stats([float(a['cpu_s'])/float(b['cpu_s']) for a,b in zip(moc,rr)])
        out['PRC_faster_blocks']=sum(v>1 for v in ratios)
    result.append(out)
gate_effect=[]
for fluid,local in [('ng','ng_prc_local_dt18'),('h2','h2_prc_local_dt6')]:
    old=by[fluid+'_prc'];new=by[local]
    step_ratio=int(new[0]['steps'])/int(old[0]['steps'])
    ratios=[float(n['integration_s'])/float(o['integration_s']) for o,n in zip(old,new)]
    gate_effect.append(dict(fluid=fluid,global_setting=fluid+'_prc',pipewise_setting=local,
                           accepted_step_count_ratio=step_ratio,
                           paired_pipewise_over_global_PRC=stats(ratios),
                           paired_pipewise_over_global_PRC_cpu=stats([float(n['cpu_s'])/float(o['cpu_s']) for o,n in zip(old,new)]),
                           cost_ratio_divided_by_step_ratio=stats([v/step_ratio for v in ratios])))
summary=dict(scope=plan['scope'],rows=result,gate_effect=gate_effect,retained_measured_runs=len(rows),
             total_wall_cpu_flags=sum(r['wall_cpu_flags'] for r in result),
             note='The six settings were fixed before timing; this comparison does not re-optimize the continuous dt or mesh space. CPU and wall results retain all runs.')
(D/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
for r in result:
    print(r['name'],r['integration_seconds'],'ratio',r.get('paired_MOC_over_PRC'))
print('gate_effect',json.dumps(gate_effect))
