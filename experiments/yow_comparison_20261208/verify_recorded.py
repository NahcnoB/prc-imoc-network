"""Recalculate the archived pressure gates, selections and paired timing summaries."""
from pathlib import Path
import csv,json,math,statistics
from campaign import nodes,distribution
R=Path(__file__).resolve().parents[2]
E=R/'evidence/yow_comparison_recorded'
B=R/'experiments/public_gas_mass_audit'
p=json.loads((E/'plan.json').read_text())
s=json.loads((E/'screen_summary.json').read_text())
t=json.loads((E/'timing_plan.json').read_text())
summary=json.loads((E/'timing_summary.json').read_text())
checks=0

def close(x,y,tol=1e-11):
 global checks
 if not math.isclose(x,y,rel_tol=tol,abs_tol=tol):raise AssertionError((x,y))
 checks+=1

refs={f:nodes(B/'reference'/f/'nodes.csv') for f in ['ng','h2']}
den={f:math.sqrt(math.fsum((v-a[(0,k[1])])**2 for k,v in a.items())/len(a)) for f,a in refs.items()}
rows={r['name']:r for r in s['rows']}
for r in rows.values():
 a=nodes(E/'screen'/r['name']/'nodes.csv');ref=refs[r['fluid']]
 assert a.keys()==ref.keys()
 err=[a[k]-ref[k] for k in ref]
 rms=math.sqrt(math.fsum(x*x for x in err)/len(err));mx=max(map(abs,err))
 close(rms,r['pressure_rms_pa']);close(mx,r['pressure_max_pa'])
 sens=p['reference_sensitivity'][r['fluid']]
 ir=100*(rms+sens['rms_sensitivity_pa']+r['output_interp_rms_pa'])/den[r['fluid']]
 im=100*(mx+sens['maximum_sensitivity_pa_rounded_up']+r['output_interp_max_pa'])/den[r['fluid']]
 close(ir,r['inflated_rms_pct']);close(im,r['inflated_max_pct'])
 pressure=(ir<=.5 and im<=2)
 assert r['pass_global']==(pressure and r['trap_global_pct']<=.1)
 assert r['pass_pipewise']==(pressure and r['trap_global_pct']<=.1 and r['trap_pipe_pct']<=.1)
 checks+=2
for search in s['searches']:
 passing=[r for r in rows.values() if r['fluid']==search['fluid'] and r['method']==search['method'] and r['pass_'+search['criterion']]]
 assert max(passing,key=lambda r:r['dt'])['name']==search['selected']
 assert search['relative_width']<=.01
 checks+=2
raw=list(csv.DictReader((E/'timing_raw.csv').open()))
assert len(raw)==120
by={}
for r in raw:
 assert r['succeeded']=='True' and r['output_identical']=='True'
 by.setdefault(r['name'],{})[int(r['block'])]=r
for pair in summary['pairs']:
 ratios=[float(by[pair['yow']][i]['integration_s'])/float(by[pair['prc']][i]['integration_s']) for i in range(20)]
 for k,v in distribution(ratios).items():close(v,pair['ratio'][k])
print(json.dumps({'passed':True,'checks':checks,'screen_configurations':len(rows),'timing_rows':len(raw),'searches':len(s['searches'])},indent=2))
