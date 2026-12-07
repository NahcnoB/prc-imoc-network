from pathlib import Path
import subprocess,json,time,hashlib
D=Path(__file__).resolve().parent;R=D.parents[1];P=json.loads((D/'local_sensitivity_plan.json').read_text());rows=[]
for c in P['configs']:
 out=R/'results/public_gas_mass_audit'/c['name']
 if out.exists():raise RuntimeError('Refuse existing '+str(out))
 cmd=[str(D/'runner_diagnostic'),'--case',str(D/'inputs'/c['fluid']),'--method','prc','--dt',format(c['dt'],'.17g'),'--duration','86400','--audit','--output',str(out)]
 t=time.time();r=subprocess.run(cmd,text=True,capture_output=True);out.mkdir(exist_ok=True);(out/'stdout.txt').write_text(r.stdout);(out/'stderr.txt').write_text(r.stderr)
 rows.append(dict(**c,command=cmd,returncode=r.returncode,elapsed_diagnostic=time.time()-t));(D/'local_execution.json').write_text(json.dumps(rows,indent=2)+'\n');print(c['name'],r.returncode,round(time.time()-t,2),flush=True)
 if r.returncode:raise RuntimeError(r.stderr)
