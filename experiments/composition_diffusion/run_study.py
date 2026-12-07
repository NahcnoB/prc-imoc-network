#!/usr/bin/env python3
from pathlib import Path
import subprocess,os,time,json
root=Path(__file__).resolve().parents[2];exe=root/'experiments/composition_diffusion/build/composition_runner';evidence=root/'evidence/composition_diffusion'
jobs=[]
for forcing in ('smooth','sharp'):
 for scheme in ('legacy','upwind_rk2','muscl_rk2'):
  for level in range(6):jobs.append((forcing,level,scheme,'forward'))
 jobs.append((forcing,6,'muscl_rk2','forward'))
 jobs.append((forcing,6,'legacy','forward'))
# Array orientation equivalence and smooth no-change control.
for scheme in ('legacy','upwind_rk2','muscl_rk2'):
 jobs.append(('smooth',2,scheme,'reverse'));jobs.append(('constant',2,scheme,'forward'))
log=[]
for forcing,level,scheme,direction in jobs:
 name=f'{forcing}_{scheme}_L{level}'+('_reverse' if direction=='reverse' else '')
 dst=evidence/'runs'/name
 if (dst/'summary.csv').exists():continue
 env=os.environ.copy();env['COMPOSITION_SCHEME']=scheme
 t=time.time();run=subprocess.run([str(exe),forcing,str(level),str(dst),direction],env=env,text=True,capture_output=True)
 entry=dict(case=name,exit_code=run.returncode,elapsed_s=time.time()-t,stdout=run.stdout,stderr=run.stderr);log.append(entry)
 print(name,run.stdout.strip(),run.stderr.strip(),flush=True)
 (evidence/'run_log.json').write_text(json.dumps(log,indent=2)+'\n')
 if run.returncode:raise SystemExit(run.returncode)
