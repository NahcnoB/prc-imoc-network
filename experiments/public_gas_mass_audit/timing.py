"""Separate, predeclared timing of local-gate passing settings; no pipe observer."""
from pathlib import Path
import json,csv,hashlib,random,subprocess,time,os,datetime
D=Path(__file__).resolve().parent;R=D.parents[1];out=R/'results/public_gas_mass_audit/timing'
summary=json.loads((D/'summary.json').read_text())['rows']
configs=[r for r in summary if ('_local_' in r['name'] and r['pass_local_pressure_and_mass']) or r['name'] in ['ng_moc','h2_moc']]
assert len(configs)==7 and all(r['pass_local_pressure_and_mass'] and r['pass_pressure_sensitivity'] for r in configs)
seed=20261207;rng=random.Random(seed);orders=[]
for block in range(30):
 order=[r['name'] for r in configs];rng.shuffle(order);orders.append(order)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
threadvars={k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']}
plan=dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Fastest measured median only among pressure+worst-pipe0.1% passing dt values in the declared fixed 5km sweep. Historical global PM and historical timings unchanged.',blocks=30,untimed_full_run_warmups_per_config=1,seed=seed,orders=orders,configs=[{k:r[k] for k in ['name','fluid','method','dt','pressure_rms_pct','pressure_max_pct','worst_pipe_initial_pct']} for r in configs],binary_sha256=sha(D/'runner_original'),compiler=(D/'compiler.txt').read_text(),flags='-O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE',thread_environment=threadvars,timing_scope='Original frozen benchmark integration timer: original every-step residual checks and in-memory native node recording included. Additional pipewise observer absent. Parsing, solver initialization, output alignment and disk I/O excluded. Original and MOC same executable.',summary='median, inclusive IQR, min/max; within-block MOC/PRC ratios; retain all runs without exclusion or bootstrap',quiet_window='Root confirms no heavy numerical tasks; independent auditor finished before start; general OS activity not removed')
if out.exists():raise RuntimeError('Refuse existing timing output')
(D/'timing_plan.json').write_text(json.dumps(plan,indent=2)+'\n')
out.mkdir(parents=True)
def context(name):
 (D/name).write_text(subprocess.run(['ps','-axo','pid,pcpu,comm'],capture_output=True,text=True).stdout)
context('timing_processes_before.txt');env=os.environ.copy();env.update(threadvars);lookup={r['name']:r for r in configs};allrows=[]
def run(name,dest):
 c=lookup[name];cmd=[str(D/'runner_original'),'--case',str(D/'inputs'/c['fluid']),'--method',c['method'],'--dt',format(c['dt'],'.17g'),'--output',str(dest)]
 r=subprocess.run(cmd,text=True,capture_output=True,env=env)
 if r.returncode:raise RuntimeError(r.stderr)
 (dest/'stdout.txt').write_text(r.stdout);(dest/'stderr.txt').write_text(r.stderr)
 assert (dest/'nodes.csv').read_bytes()==(R/'results/public_gas_mass_audit'/name/'nodes.csv').read_bytes()
 return next(csv.DictReader((dest/'timing.csv').open()))
for c in configs:run(c['name'],out/('warmup_'+c['name']))
started=time.time()
for block,order in enumerate(orders):
 for pos,name in enumerate(order):
  row=run(name,out/f'block_{block:02d}'/name);allrows.append(dict(block=block,position=pos,name=name,**row))
 with (D/'timing_raw.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=allrows[0].keys());w.writeheader();w.writerows(allrows)
 print('block',block+1,'of30','elapsed',round(time.time()-started,1),flush=True)
context('timing_processes_after.txt');assert sha(D/'runner_original')==plan['binary_sha256']
(D/'timing_completion.json').write_text(json.dumps(dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),rows=len(allrows),all_output_histories_byte_identical=True,elapsed_total_not_integration_metric=time.time()-started),indent=2)+'\n')
