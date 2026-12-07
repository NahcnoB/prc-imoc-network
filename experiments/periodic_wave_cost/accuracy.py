from pathlib import Path
import numpy as np,json,subprocess,concurrent.futures,csv,hashlib
from scipy.interpolate import interp1d
D=Path(__file__).resolve().parent
plan=json.loads((D/'plan.json').read_text());m=json.loads((D/'reference_plan.json').read_text());ref=np.load(D/'reference_N4096_cfl0.2.npz');times=ref['times'];p=ref['p'];common=np.array(m['common_reference_indices']);common_times=times[common];common_p=p[common,::16]
def run(r):
 out=D/'accuracy'/r['tag'];out.mkdir(parents=True,exist_ok=True)
 cmd=[str(D/'wave_runner'),str(D/'heos.csv'),r['mode'],str(r['N']),str(r['steps']),'1',str(out),str(m['T'])]
 if not (out/'diagnostics.json').exists():
  done=subprocess.run(cmd,text=True,capture_output=True);(out/'command.json').write_text(json.dumps(cmd));(out/'stdout.json').write_text(done.stdout);(out/'stderr.txt').write_text(done.stderr)
  if done.returncode:return dict(**r,returncode=done.returncode,error=done.stderr)
 a=np.loadtxt(out/'probes.csv',delimiter=',',skiprows=1);allp=np.loadtxt(out/'all_nodes.csv',delimiter=',',skiprows=1);idx=np.array(r['reference_indices']);nativep=p[idx,::16];e=a[:,1:]-nativep
 native_rms=float(np.sqrt(np.trapz(np.mean(e*e,axis=1),a[:,0])/m['T']));native_max=float(abs(e).max());full_e=allp[:,1:]-p[idx,::512//r['N']]
 aligned=np.column_stack([np.interp(common_times,a[:,0],a[:,j+1]) for j in range(32)]);ec=aligned-common_p
 crms=float(np.sqrt(np.trapz(np.mean(ec*ec,axis=1),common_times)/m['T']));cmax=float(abs(ec).max());diag=json.loads((out/'diagnostics.json').read_text())
 result=dict(**r,returncode=0,native_rms_pa=native_rms,native_max32_pa=native_max,native_max_all_grid_pa=float(abs(full_e).max()),common_linear_rms_pa=crms,common_linear_max_pa=cmax,**diag)
 result['pass']=native_rms<=1000 and native_max<=5000 and crms<=1000 and cmax<=5000 and diag['mass_max_percent']<=.1
 print(r['tag'],'PASS' if result['pass'] else 'FAIL',round(native_rms,3),round(crms,3),flush=True)
 return result
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(run,plan))
(D/'accuracy.json').write_text(json.dumps(rows,indent=2)+'\n')
cols=[k for k in rows[0] if k!='reference_indices']
with (D/'accuracy.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore');w.writeheader();w.writerows(rows)
summary={mode:{'total':sum(r['mode']==mode for r in rows),'passed':sum(r['mode']==mode and r.get('pass',False) for r in rows)} for mode in sorted(set(r['mode'] for r in rows))}
check=np.load(D/'reference_N2048_cfl0.4.npz');de=p-check['p'];summary['reference_sensitivity']={'max_abs_pa':float(abs(de).max()),'space_time_rms_pa':float(np.sqrt(np.trapz(np.mean(de*de,axis=1),times)/m['T']))}
(D/'accuracy_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(summary)
