from pathlib import Path
import csv,json,subprocess,random,datetime,os,hashlib,sys
D=Path(__file__).resolve().parent;R=D.parents[1];E=R/'evidence/implicit_comparison';B=R/'experiments/public_gas_mass_audit'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
summary=json.loads((E/'screen_summary.json').read_text());rows=summary['rows'];sel=[];selection={}
for fluid in ['ng','h2']:
 for gate in ['pass_PM','pass_localPM']:
  for method in ['box','prc','moc']:
   eligible=[r for r in rows if r['fluid']==fluid and r['method']==method and r[gate]]
   assert eligible
   c=max(eligible,key=lambda r:r['dt']);selection[f'{fluid}_{gate}_{method}']=c['name']
   if c['name'] not in [a['name'] for a in sel]:sel.append({k:c[k] for k in ['name','fluid','method','dt']})
p=E/'timing_plan.json'
if not p.exists():
 rng=random.Random(2026120704);orders=[]
 for i in range(20):names=[r['name'] for r in sel];rng.shuffle(names);orders.append(names)
 plan=dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),selection=selection,configs=sel,orders=orders,blocks=20,untimed_full_run_warmups=1,binary_sha256=sha(D/'runner'),screen_summary_sha256=sha(E/'screen_summary.json'),flags='-O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE',scope='Same process binary per configuration; full integration including common per-pipe diagnostic/native node samples and original method checks. Setup separately recorded. Parsing/output excluded. All repeated blocks retained.')
 p.write_text(json.dumps(plan,indent=2)+'\n');print('Prepared timing plan only; run with --run after quiet window confirmed.',flush=True)
if '--run' not in sys.argv:sys.exit()
plan=json.loads(p.read_text());assert sha(D/'runner')==plan['binary_sha256'];assert not(E/'timing_complete.json').exists()
env=os.environ.copy();env.update({k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']})
def context():
 out={}
 for cmd in [['uptime'],['ps','-axo','pid,pcpu,comm'],['sw_vers'],['sysctl','-n','hw.model','machdep.cpu.brand_string','hw.physicalcpu','hw.logicalcpu','hw.memsize']]:
  r=subprocess.run(cmd,capture_output=True,text=True);out[' '.join(cmd)]=r.stdout
 return out
(E/'timing_context_before.json').write_text(json.dumps(context(),indent=2))
by={r['name']:r for r in plan['configs']};runs=E/'timing_runs';runs.mkdir(exist_ok=True)
def run(name,tag):
 c=by[name];out=runs/f'{tag}_{name}';q=subprocess.run([str(D/'runner'),'--case',str(B/'inputs'/c['fluid']),'--output',str(out),'--method',c['method'],'--dt',format(c['dt'],'.17g')],capture_output=True,text=True,env=env);assert q.returncode==0,(q.stdout,q.stderr)
 t=next(csv.DictReader((out/'timing.csv').open()));assert sha(out/'nodes.csv')==sha(E/'screen'/name/'nodes.csv'),('changed nodes',name)
 return t
for name in by:run(name,'warmup')
raw=[]
for block,order in enumerate(plan['orders']):
 for order_index,name in enumerate(order):raw.append(dict(block=block,order_index=order_index,name=name,**run(name,f'b{block:02d}')))
 with(E/'timing_raw.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=raw[0].keys());w.writeheader();w.writerows(raw)
 print('block',block+1,'/',plan['blocks'],flush=True)
(E/'timing_context_after.json').write_text(json.dumps(context(),indent=2))
(E/'timing_complete.json').write_text(json.dumps(dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),blocks=len(plan['orders']),runs=len(raw),binary_sha256=sha(D/'runner'),all_nodes_identical_to_screen=True),indent=2)+'\n')
