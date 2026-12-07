from pathlib import Path
import subprocess,os,json,time
r=Path(__file__).resolve().parents[2];e=r/'experiments/composition_diffusion';out=r/'evidence/composition_diffusion';log=[]
for scheme in ['legacy','upwind_rk2','muscl_rk2']:
 for level in [2,4,5,6]:
  dst=out/'runs'/f'rapid_{scheme}_L{level}';env=os.environ.copy();env['COMPOSITION_SCHEME']=scheme
  t=time.time();run=subprocess.run([str(e/'build/composition_runner'),'rapid',str(level),str(dst),'forward'],env=env,text=True,capture_output=True)
  log.append(dict(scheme=scheme,level=level,exit_code=run.returncode,elapsed=time.time()-t,stdout=run.stdout,stderr=run.stderr));print(log[-1],flush=True)
  (out/'rapid_run_log.json').write_text(json.dumps(log,indent=2)+'\n')
  if run.returncode:raise SystemExit(run.returncode)
