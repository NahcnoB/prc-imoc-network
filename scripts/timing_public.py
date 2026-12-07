#!/usr/bin/env python3
"""Fresh randomized-block retiming; no archived binary/hardware identity required."""
from pathlib import Path
import argparse,csv,hashlib,json,os,platform,random,statistics,subprocess,time
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--blocks',type=int,default=20);p.add_argument('--seed',type=int,default=2026120704);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
rows=json.loads((R/'evidence/implicit_comparison/screen_summary.json').read_text())['rows'];selected={}
for fluid in ('ng','h2'):
 for gate in ('pass_PM','pass_localPM'):
  for method in ('prc','moc','box'):
   eligible=[r for r in rows if r['fluid']==fluid and r['method']==method and r[gate]]
   c=max(eligible,key=lambda r:r['dt']);selected[c['name']]={k:c[k] for k in ('name','fluid','method','dt')}
rng=random.Random(a.seed);orders=[]
for i in range(a.blocks):names=list(selected);rng.shuffle(names);orders.append(names)
exe=R/'experiments/implicit_comparison/runner';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
plan={'selection':'largest passing dt in retained screen; rerun screen first to update candidate evidence','configs':selected,'seed':a.seed,'orders':orders,'blocks':a.blocks,'warmups_per_config':1,'executable_sha256':sha(exe),'platform':platform.platform(),'scope':'fresh initialization and integration timers; file output excluded; compare only within this run','flags_record':'build/build_record.json','historical_speedups_reproduced':False}
(a.out/'plan.json').write_text(json.dumps(plan,indent=2)+'\n')
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
raw=[];baseline={}
def run(name,tag):
 c=selected[name];dest=a.out/tag/name
 q=subprocess.run([str(exe),'--case',str(R/'experiments/public_gas_mass_audit/inputs'/c['fluid']),'--output',str(dest),'--method',c['method'],'--dt',str(c['dt'])],env=env,capture_output=True,text=True)
 if q.returncode:raise RuntimeError(q.stderr)
 h=sha(dest/'nodes.csv')
 if name in baseline:assert baseline[name]==h,'repeated trajectories differ'
 else:baseline[name]=h
 return next(csv.DictReader((dest/'timing.csv').open()))
for name in selected:run(name,'warmup')
for block,order in enumerate(orders):
 for position,name in enumerate(order):raw.append({'block':block,'position':position,'name':name,**run(name,f'block_{block:02d}')})
 with (a.out/'raw.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(raw[0]));w.writeheader();w.writerows(raw)
 print('Block',block+1,'/',a.blocks,flush=True)
summary={name:{'median_integration_s':statistics.median(float(r['integration_s']) for r in raw if r['name']==name),'repetitions':a.blocks} for name in selected}
(a.out/'summary.json').write_text(json.dumps({'status':'passed','scope':plan['scope'],'results':summary},indent=2)+'\n')
