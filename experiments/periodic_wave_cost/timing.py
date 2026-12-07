"""Rerun only in a quiet-machine window. --run confirms this timing action."""
from pathlib import Path
import numpy as np,json,subprocess,random,csv,platform,hashlib,sys
from scipy.interpolate import interp1d
D=Path(__file__).resolve().parent
postprocess_only='--postprocess-only' in sys.argv
if not postprocess_only and '--run' not in sys.argv:
 raise SystemExit('Use --run on a quiet machine, or --postprocess-only after accuracy runs exist.')
rows=json.loads((D/'accuracy.json').read_text());passed=[r for r in rows if r.get('pass')];m=json.loads((D/'reference_plan.json').read_text());rng=random.Random(20261014)
def call(r,batch):
 cmd=[str(D/'wave_runner'),str(D/'heos.csv'),r['mode'],str(r['N']),str(r['steps']),str(batch),'timing',str(m['T'])]
 done=subprocess.run(cmd,text=True,capture_output=True,check=True);v=json.loads(done.stdout)
 if v['accuracy_mode_with_full_grid_capture']:raise RuntimeError('timing unexpectedly captures whole grid')
 return v
if not postprocess_only:
 calibration=[]
 for r in passed:
  warm=call(r,1);batch=max(1,int(np.ceil(.23/warm['integration_seconds_per_run'])));v=call(r,batch)
  if v['integration_seconds_sum']<.2:batch=int(np.ceil(batch*.23/v['integration_seconds_sum']));v=call(r,batch)
  r['timing_batch']=batch;calibration.append(dict(tag=r['tag'],batch=batch,warmup=warm,calibration=v));print('calibrated',r['tag'],batch,flush=True)
 (D/'batch_calibration.json').write_text(json.dumps(calibration,indent=2)+'\n');records=[]
 for block in range(7):
  order=passed.copy();rng.shuffle(order)
  for position,r in enumerate(order):
   v=call(r,r['timing_batch']);v.update(tag=r['tag'],block=block,position=position);records.append(v)
  (D/'timing_raw.json').write_text(json.dumps(records,indent=2)+'\n');print('completed block',block+1,'of 7',flush=True)
else:
 records=json.loads((D/'timing_raw.json').read_text());calibration=json.loads((D/'batch_calibration.json').read_text())
 for r in passed:r['timing_batch']=next(c['batch'] for c in calibration if c['tag']==r['tag'])
assert len(records)==7*len(passed)
for r in passed:
 samples=[v for v in records if v['tag']==r['tag']];assert sorted(v['block'] for v in samples)==list(range(7))
 ts=[v['integration_seconds_per_run'] for v in samples];r.update(time_median=float(np.median(ts)),time_min=float(min(ts)),time_max=float(max(ts)))
(D/'timing_summary.json').write_text(json.dumps(passed,indent=2)+'\n')
winners=[min([r for r in passed if r['mode']==mode],key=lambda r:r['time_median']) for mode in ['FrozenFoot','SharedCellMidpoint','SharedCellPredictorCorrector','MOC']]
moc=next(r['time_median'] for r in winners if r['mode']=='MOC');ref=np.load(D/'reference_N4096_cfl0.2.npz');ix=np.array(m['common_reference_indices']);t=ref['times'][ix];p=ref['p'][ix,::16]
for w in winners:
 w['speedup_vs_selected_moc']=moc/w['time_median'];a=np.loadtxt(D/'accuracy'/w['tag']/'probes.csv',delimiter=',',skiprows=1)
 # The same mathematical end time can differ by 1 ULP after accumulated dt.
 # Clip only floating-point endpoint overshoot; never extrapolate real missing time.
 tc=np.clip(t,a[0,0],a[-1,0]);snap=float(np.max(abs(tc-t)))
 if snap>64*np.finfo(float).eps*max(1.,m['T']):raise ValueError('physical observation interval is not covered')
 w['alignment_endpoint_roundoff_snap_s']=snap
 q=interp1d(a[:,0],a[:,1:],axis=0,kind='quadratic')(tc);e=q-p
 w['common_quadratic_rms_pa']=float(np.sqrt(np.trapz(np.mean(e*e,axis=1),t)/m['T']));w['common_quadratic_max_pa']=float(abs(e).max())
 linear=np.column_stack([np.interp(t,a[:,0],a[:,j+1]) for j in range(32)]);d=q-linear
 w['alignment_quadratic_minus_linear_rms_pa']=float(np.sqrt(np.trapz(np.mean(d*d,axis=1),t)/m['T']));w['alignment_quadratic_minus_linear_max_pa']=float(abs(d).max())
(D/'winners.json').write_text(json.dumps(winners,indent=2)+'\n')
with (D/'timing_raw.csv').open('w') as f:
 writer=csv.DictWriter(f,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
def sysctl(key):
 import os
 if platform.system()!='Darwin':return str(os.cpu_count()) if key=='hw.ncpu' else platform.processor()
 return subprocess.run(['sysctl','-n',key],capture_output=True,text=True,check=True).stdout.strip()
(D/'timing_machine.json').write_text(json.dumps(dict(platform=platform.platform(),machine=platform.machine(),processor=platform.processor(),cpu_brand=sysctl('machdep.cpu.brand_string'),logical_cpu_count=int(sysctl('hw.ncpu')),random_seed=20261014,blocks=7,binary_sha256=hashlib.sha256((D/'wave_runner').read_bytes()).hexdigest(),minimum_batch_integration_s=min(v['integration_seconds_sum'] for v in records),timing_scope="integration + 32-probe memory output + common physical inventory check + each method's built-in diagnostics; constructors/EOS/import/alignment/disk excluded",postprocessing_endpoint_policy='clip only within 64 double eps of interval endpoint'),indent=2)+'\n')
print('WINNERS',json.dumps(winners,indent=2),flush=True)
