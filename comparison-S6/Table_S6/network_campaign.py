# Relocated campaign driver. Process inventory and system logging omitted.
"""Fixed grids, identical CFL ladders, pressure-only selection; all outcomes retained."""
import argparse,csv,hashlib,itertools,json,math,os,random,shutil,subprocess,tempfile,time
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent;R=D;E=D/'new_runs'
B=OLD=R
EXE=D/'network/runner'
METHODS=['prc','yow','box'];CFL=[.5,.75,1,1.25,1.5,2,3,4,6,8,10,12,16,24,32,48,64]
CAPS=[(.25,1.),(.5,2.),(1.,4.)]
ENV={**os.environ,**{k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']}}
def save(p,x):
 p.parent.mkdir(parents=True,exist_ok=True);q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');q.replace(p)
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def csvout(p,rows):
 if not rows:return
 with p.open('w',newline='') as f:
  keys=list(dict.fromkeys(k for r in rows for k in r));w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)
def cfgs():
 out=[]
 for f,k,c,m in itertools.product(['ng','h2'],[2],CFL,METHODS):out.append(dict(id=f'{f}_{m}_k{k}_C{c:g}',fluid=f,k=k,cfl=c,method=m))
 for f,c,m in itertools.product(['ng','h2'],[1,4],METHODS):out.append(dict(id=f'{f}_{m}_k8_C{c:g}',fluid=f,k=8,cfl=c,method=m))
 return out
def speeds():return load(OLD/'reference_parameters.json')['speeds_m_s']
def plan():
 files=[EXE,D/'build.sh',Path(__file__),OLD/'reference_parameters.json']+[p for p in (D/'network').rglob('*') if p.is_file() and p.suffix in ['.cpp','.hpp']]
 for f in ['ng','h2']:
  files+=[B/'reference'/f/'nodes.csv']
  for k in [2,8]:files+=list((OLD/'inputs'/f/f'k{k}').glob('*'))
 data=dict(configurations=cfgs(),methods={'prc':'original PRC','yow':'conventional iMOC, Koo2022 Eq12','box':'Implicit FDM, backward-Euler box'},
  fixed_mesh='Primary dx5000m, (4,14,2,12,16) reaches; additional dx1250m at CFL1,4. No cross-grid cost selection.',
  pressure_criteria_percent=CAPS,pressure_denominator='RMS pressure excursion of the reference at nodes2,3,4,5, 0..24h each60s',
  pressure_only=True,pressure_acceptance='Primary uses raw error plus archived reference sensitivity plus linear/quadratic alignment indicator; raw-only winners also retained separately.',actual_match='max(norms)/min(norms)-1<=0.05 for BOTH RMS and maximum',inventory_gate=False,inventory='Retained as diagnostics, not a pressure acceptance condition.',
  sampling='Same stored fine reference, linear alignment; quadratic alignment and stored reference uncertainty also reported.',
  time_steps='dt=CFL*dx/c; identical last partial step to24h; both nominal dt and native times verified',
  timing='One warmup+20 randomized serial blocks for every successful configuration, same integration+nodal recording+pipewise observer; parsing/setup/output excluded; method stage clocks disabled.',
  optimization='Shared source/work caches, accepted residual reuse, PRC one-factor three-RHS and pattern-checked sparse/dense junction solves. Comparators analytic global Newton with constant-pattern SparseLU; no claim of optimal solvers.',
  finite_search=True,seed=2026120920,source_sha256={str(p):sha(p) for p in files if p.is_file()})
 if (E/'plan.json').exists():assert json.loads(json.dumps(data))==load(E/'plan.json'),'Frozen plan/source changed'
 else:save(E/'plan.json',data)
 return data
def run_contract(c,out):
 dt=c['cfl']*(10000/c['k'])/speeds()[c['fluid']]
 cmd=[str(EXE),'--case',str(OLD/'inputs'/c['fluid']/f"k{c['k']}"),'--output',str(out),'--method',c['method'],'--dt',format(dt,'.17g'),'--duration','86400']
 return dict(**c,dt_s=dt,command=cmd,binary_sha256=sha(EXE),plan_sha256=sha(E/'plan.json'))
def cached_run(c,out):
 z=load(out/'run.json');contract=run_contract(c,out)
 if any(z.get(k)!=v for k,v in contract.items()):raise RuntimeError('Cached configuration/source changed: '+str(out))
 if z['success']:
  required=['nodes.csv','nodes_quadratic.csv','pipes.csv','native.csv','final_field.csv']
  if set(z.get('hashes',{}))!=set(required):raise RuntimeError('Incomplete cached hashes: '+str(out))
  if any(not (out/f).is_file() or sha(out/f)!=z['hashes'][f] for f in required):raise RuntimeError('Cached numerical output changed: '+str(out))
  if not (out/'timing.csv').is_file() or sha(out/'timing.csv')!=z.get('timing_sha256'):raise RuntimeError('Cached timing metadata changed: '+str(out))
 return z
def run(c,out):
 if out.exists():raise RuntimeError('Unregistered existing output preserved: '+str(out))
 contract=run_contract(c,out);dt=contract['dt_s'];cmd=contract['command']
 try:p=subprocess.run(cmd,env=ENV,capture_output=True,text=True,timeout=300)
 except subprocess.TimeoutExpired:
  out.mkdir(parents=True,exist_ok=True);z=dict(**contract,success=False,returncode=-9,failure='300s execution timeout; not classified as numerical instability');save(out/'run.json',z);return z
 out.mkdir(parents=True,exist_ok=True)
 (out/'stdout.txt').write_text(p.stdout);(out/'stderr.txt').write_text(p.stderr)
 z=dict(**contract,success=p.returncode==0,returncode=p.returncode)
 if z['success'] and not all((out/f).is_file() for f in ['timing.csv','nodes.csv','nodes_quadratic.csv','pipes.csv','native.csv','final_field.csv']):z.update(success=False,failure='Successful process did not export all required files')
 if z['success']:
  t=next(csv.DictReader((out/'timing.csv').open()));z['timing']={k:(float(v) if k!='method' else v) for k,v in t.items()}
  z['hashes']={f:sha(out/f) for f in ['nodes.csv','nodes_quadratic.csv','pipes.csv','native.csv','final_field.csv']}
  z['timing_sha256']=sha(out/'timing.csv')
  if not all(math.isfinite(v) for k,v in z['timing'].items() if k!='method'):raise RuntimeError('Nonfinite timing/diagnostic metadata: '+str(out))
  if z['timing']['dt_s']!=dt or z['timing']['steps']<1 or z['timing']['steps']!=int(z['timing']['steps']):raise RuntimeError('Incorrect dt/step metadata: '+str(out))
 save(out/'run.json',z);return z
def nodes(p):
 return {(round(float(r['time_s']),6),r['node_id']):float(r['pressure_pa']) for r in csv.DictReader(p.open()) if r['node_id'] in ['2','3','4','5']}
def norm(a,b):
 assert a.keys()==b.keys();d=np.array([a[k]-b[k] for k in b]);return dict(rms=float(np.sqrt(np.mean(d*d))),maximum=float(np.max(np.abs(d))))
def screen():
 plan();refs={f:nodes(B/'reference'/f/'nodes.csv') for f in ['ng','h2']};rows=[]
 for c in cfgs():
  out=E/'screen'/c['id'];z=cached_run(c,out) if (out/'run.json').exists() else run(c,out)
  if z['success']:
   ref=refs[c['fluid']];den=np.sqrt(np.mean([(v-ref[(0.,key[1])])**2 for key,v in ref.items()]))
   z['excursion_pa']=float(den);z['pressure']=norm(nodes(out/'nodes.csv'),ref);z['quadratic']=norm(nodes(out/'nodes_quadratic.csv'),ref)
   z['pressure_percent']={k:100*v/den for k,v in z['pressure'].items()}
   ss=load(OLD/'reference_parameters.json')['reference_sensitivity'][c['fluid']];tt=z['timing'];z['pressure_guarded_percent']=dict(rms=100*(z['pressure']['rms']+ss['rms_sensitivity_pa']+tt['output_interp_rms_pa'])/den,maximum=100*(z['pressure']['maximum']+ss['maximum_sensitivity_pa_rounded_up']+tt['output_interp_max_pa'])/den)
  rows.append(z);save(E/'screen.json',rows);print('screen',c['id'],z['success'],z.get('pressure_percent'),flush=True)
 return rows
def stats(a):
 q=np.quantile(a,[.25,.5,.75]);return dict(q25=float(q[0]),median=float(q[1]),q75=float(q[2]),n=len(a))
def context():
 return {'serial':True,'seed':2026120920}
def timing():
 plan();rows=[r for r in load(E/'screen.json') if r['success']];by={r['id']:r for r in rows}
 records=load(E/'timing_records.json') if (E/'timing_records.json').exists() else [];done={(r['block'],r['id']) for r in records}
 save(E/'environment_before.json',context());rng=random.Random(2026120920)
 scratch=Path(tempfile.mkdtemp(prefix='prc_opt_net_'));save(E/'scratch.json',{'path':str(scratch)})
 for block in range(-1,20):
  ids=list(by);rng.shuffle(ids)
  for order,i in enumerate(ids):
   if (block,i) in done:continue
   c={k:by[i][k] for k in ['id','fluid','method','k','cfl']};out=scratch/f'b{block}_{i}';r=run(c,out)
   if not r['success'] or r['hashes']!=by[i]['hashes']:raise RuntimeError('timing failed or output identity changed '+i)
   records.append(dict(block=block,order=order,id=i,integration_s=r['timing']['integration_s'],init_s=r['timing']['init_s'],output_identity=True))
   save(E/'timing_records.json',records);shutil.rmtree(out)
  print('timing block',block,'records',len(records),flush=True)
 save(E/'environment_after.json',context());shutil.rmtree(scratch)
def native_times(r):
 path=E/'screen'/r['id']/'native.csv';a=np.genfromtxt(path,delimiter=',',names=True)
 if not all(np.all(np.isfinite(a[name])) for name in a.dtype.names):raise RuntimeError('Nonfinite native output: '+str(path))
 t=np.asarray(a['time_s'][a['node_index']==0]);steps=int(r['timing']['steps']);dt=r['dt_s']
 if len(t)!=steps+1 or len(t)<2 or not np.all(np.diff(t)>0):raise RuntimeError('Native count/order mismatch: '+str(path))
 if abs(t[0])>1e-8 or abs(t[-1]-86400)>1e-8:raise RuntimeError('Native duration mismatch: '+str(path))
 if not math.isfinite(dt) or dt<=0 or r['timing']['dt_s']!=dt:raise RuntimeError('Invalid native dt: '+str(path))
 expected=np.minimum(np.arange(steps+1,dtype=float)*dt,86400.)
 if np.max(np.abs(t-expected))>=1e-8:raise RuntimeError('Native times violate common fixed-step policy: '+str(path))
 return t
def report():
 plan();rows=load(E/'screen.json');ok=[r for r in rows if r['success']];ts=[r for r in load(E/'timing_records.json') if r['block']>=0]
 times={r['id']:stats([x['integration_s'] for x in ts if x['id']==r['id']]) for r in ok}
 ratios=lambda a,b:stats([next(x['integration_s'] for x in ts if x['id']==a and x['block']==j)/next(x['integration_s'] for x in ts if x['id']==b and x['block']==j) for j in range(20)])
 same=[];native=[]
 for f,k,c in sorted({(z['fluid'],z['k'],z['cfl']) for z in cfgs()}):
  group=[r for r in ok if r['fluid']==f and r['k']==k and r['cfl']==c]
  if not group:
   native.append(dict(fluid=f,k=k,cfl=c,methods=0,complete_three_method_comparison=False,missing_methods=METHODS.copy(),same_steps=None,same_dt=None,max_native_time_discrepancy_s=None));continue
  tt=[]
  for r in group:
   r['cost']=times[r['id']];same.append(dict(id=r['id'],fluid=f,k=k,dx_m=10000/k,cfl=c,method=r['method'],dt_s=r['dt_s'],rms_pa=r['pressure']['rms'],maximum_pa=r['pressure']['maximum'],rms_pct=r['pressure_percent']['rms'],max_pct=r['pressure_percent']['maximum'],median_s=r['cost']['median'],q25_s=r['cost']['q25'],q75_s=r['cost']['q75'],steps=r['timing']['steps'],inventory_pipe_pct=r['timing']['trap_pipe_pct']))
   tt.append(native_times(r))
  dif=max((float(np.max(np.abs(t-tt[0]))) if t.shape==tt[0].shape else 1e99) for t in tt)
  same_steps=len({r['timing']['steps'] for r in group})==1;same_dt=len({r['dt_s'] for r in group})==1
  present={r['method'] for r in group};complete=present==set(METHODS)
  native.append(dict(fluid=f,k=k,cfl=c,methods=len(group),complete_three_method_comparison=complete,missing_methods=[m for m in METHODS if m not in present],same_steps=same_steps,same_dt=same_dt,max_native_time_discrepancy_s=dif))
  if not (same_steps and same_dt and dif<1e-8):raise RuntimeError(f'Incompatible native grids: {f} k{k} CFL{c}')
 caps=[];flat=[];sens=load(OLD/'reference_parameters.json')['reference_sensitivity']
 for f,(rms,mx) in itertools.product(['ng','h2'],CAPS):
  wins={}
  for m in METHODS:
   passing=[r for r in ok if r['fluid']==f and r['k']==2 and r['method']==m and r['pressure_guarded_percent']['rms']<=rms and r['pressure_guarded_percent']['maximum']<=mx]
   if not passing:continue
   z=min(passing,key=lambda r:times[r['id']]['median']);wins[m]=z
   allowance=sens[f];t=z['timing'];den=z['excursion_pa']
   robust=(100*(z['pressure']['rms']+allowance['rms_sensitivity_pa']+t['output_interp_rms_pa'])/den<=rms and 100*(z['pressure']['maximum']+allowance['maximum_sensitivity_pa_rounded_up']+t['output_interp_max_pa'])/den<=mx)
   flat.append(dict(fluid=f,rms_cap_pct=rms,max_cap_pct=mx,method=m,id=z['id'],cfl=z['cfl'],dt_s=z['dt_s'],rms_pa=z['pressure']['rms'],max_pa=z['pressure']['maximum'],median_s=times[z['id']]['median'],sensitivity_allowance_pass=robust,quadratic_pass=100*z['quadratic']['rms']/den<=rms and 100*z['quadratic']['maximum']/den<=mx))
  caps.append(dict(fluid=f,rms_cap_pct=rms,max_cap_pct=mx,winners={m:z['id'] for m,z in wins.items()},cost_ratios={a+'_over_'+b:ratios(wins[a]['id'],wins[b]['id']) for a,b in itertools.combinations(wins,2)}))
 rawcaps=[]
 for f,(rms,mx),m in itertools.product(['ng','h2'],CAPS,METHODS):
  pp=[r for r in ok if r['fluid']==f and r['k']==2 and r['method']==m and r['pressure_percent']['rms']<=rms and r['pressure_percent']['maximum']<=mx]
  if pp:
   z=min(pp,key=lambda r:times[r['id']]['median']);rawcaps.append(dict(fluid=f,rms_cap_pct=rms,max_cap_pct=mx,method=m,id=z['id'],cfl=z['cfl'],median_s=times[z['id']]['median'],guarded_pass=z['pressure_guarded_percent']['rms']<=rms and z['pressure_guarded_percent']['maximum']<=mx))
 csvout(E/'pressure_caps_raw.csv',rawcaps)
 actual=[]
 for a,b in itertools.combinations(ok,2):
  if a['fluid']!=b['fluid'] or a['k']!=b['k'] or a['method']==b['method']:continue
  spread={k:abs(a['pressure'][k]-b['pressure'][k])/max(min(a['pressure'][k],b['pressure'][k]),1e-12) for k in ['rms','maximum']}
  if max(spread.values())<=.05:actual.append(dict(a=a['id'],b=b['id'],spread=spread,cost_ratio=ratios(a['id'],b['id'])))
 save(E/'final_results.json',dict(rows=same,pressure_caps=caps,actual_matched_pairs=actual,native_time_checks=native,failures=[r for r in rows if not r['success']],timing_stats=times,scope='Finite search; optimized global Newton comparators, not all possible condensed implementations. Pressure acceptance only; inventory retained.'))
 csvout(E/'same_grid.csv',same);csvout(E/'pressure_caps.csv',flat)
 print('report complete',len(ok),'successful,',len(rows)-len(ok),'failed,',len(actual),'actual error matched pairs')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('stage',choices=['plan','screen','timing','report']);a=p.parse_args();globals()[a.stage]()
