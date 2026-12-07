#!/usr/bin/env python3
"""Rebuild/run in a fresh folder; delivered evidence is never overwritten."""
from pathlib import Path
import argparse,shutil,subprocess,sys,os
D=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--level',choices=['smoke','all'],default='smoke');a=p.parse_args()
O=Path(a.out).expanduser().resolve();O.mkdir(parents=True,exist_ok=False)
for src in D.rglob('*'):
 if not src.is_file() or 'runs' in src.relative_to(D).parts or '__pycache__' in src.parts or 'provenance' in src.relative_to(D).parts:continue
 if src.suffix not in ['.py','.cpp','.hpp','.h','.sh','.csv','.json','.md','.txt']:continue
 if src.name in ['MANIFEST.json','manifest.json']:continue
 dst=O/src.relative_to(D);dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst)
env=dict(os.environ);env.setdefault('OPENBLAS_NUM_THREADS','1')
def run(cmd):
 print(' '.join(map(str,cmd)),flush=True);subprocess.run(list(map(str,cmd)),cwd=O,env=env,check=True)
run(['sh',O/'harness/build.sh'])
if a.level=='smoke':
 for fluid,top in [('ng','star'),('h2','loop')]:
  run([O/'harness/network_runner','--fluid',fluid,'--topology',top,'--m','1','--cfl','1','--out',O/'runs'/f'{fluid}_{top}_pc_m1_cfl1'])
 run([sys.executable,O/'reference/reference.py','ng','star','16','--cfl','0.4','--tau','2'])
 run([sys.executable,O/'reference/audit/check_source.py'])
else:
 for group in ['main','asymptotic','extended']:run([sys.executable,O/'run_campaign.py',group])
 run([sys.executable,O/'reference/run_pilot.py'])
 for fluid in ['ng','h2']:run([sys.executable,O/'reference/run_extension.py',fluid])
 run([sys.executable,O/'reference/analyze_quality.py'])
 run([sys.executable,O/'reference/audit/check_source.py'])
 run([sys.executable,O/'analyze.py','self'])
 run([sys.executable,O/'analyze.py','reference','256'])
 run([sys.executable,O/'audit/audit_network_results.py'])
 run([sys.executable,O/'audit/audit_reference_comparison.py'])
 run([sys.executable,O/'reference/audit/compare_pc_sensitivity.py'])
 run([sys.executable,O/'make_artifacts.py'])
 run([sys.executable,O/'verify_results.py'])
print('Completed',a.level,'reproduction in',O)
