#!/usr/bin/env python3
"""Rebuild and run in a new directory, preserving all delivered evidence."""
from pathlib import Path
import argparse,shutil,subprocess,sys,os,json
D=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--level',choices=['smoke','all'],default='smoke');a=p.parse_args()
O=Path(a.out).expanduser().resolve();O.mkdir(parents=True,exist_ok=False)
for name in ['solver','harness','reference','reference_audit']:
 for src in (D/name).rglob('*'):
  if not src.is_file() or '__pycache__' in src.parts or 'runs' in src.parts:continue
  if src.suffix not in ['.py','.cpp','.hpp','.h','.sh','.csv','.json','.md']:continue
  # Only input tables are copied from CSV; old results are not needed to rerun.
  if src.suffix=='.csv' and src.name not in ['ng_eos.csv','h2_eos.csv']:continue
  dst=O/src.relative_to(D);dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst)
for name in ['analyze.py','summarize_final.py','run_campaign.py','experiment.json','requirements.txt','CMakeLists.txt']:
 shutil.copy2(D/name,O/name)
env=dict(os.environ);env.setdefault('OPENBLAS_NUM_THREADS','1')
def run(cmd):print(' '.join(map(str,cmd)),flush=True);subprocess.run(list(map(str,cmd)),cwd=O,env=env,check=True)
run(['sh',O/'harness/build.sh'])
if a.level=='smoke':
 for fluid,top in [('ng','star'),('h2','loop')]:run([O/'harness/network_runner','--fluid',fluid,'--topology',top,'--m','1','--cfl','1','--out',O/'runs'/f'{fluid}_{top}_pc_m1_cfl1'])
 run([sys.executable,O/'reference/reference.py','ng','star','8','--tau','2'])
else:
 for group in ['main','asymptotic','extended','largest_cfl','original']:run([sys.executable,O/'run_campaign.py',group])
 for script in ['run_campaign.py','run_fine_checks.py','run_finest.py','linear_control.py','stage_audit.py','quality.py','assurance.py','endpoint_audit.py','compare_pc_sensitivity.py']:run([sys.executable,O/'reference'/script])
 run([sys.executable,O/'analyze.py','self'])
 run([sys.executable,O/'analyze.py','reference','256'])
 run([sys.executable,O/'summarize_final.py'])
 for script in ['check_reference.py','compare_eos.py','audit_self_metrics.py','check_final_table.py']:run([sys.executable,O/'reference_audit'/script])
print('Completed',a.level,'reproduction in',O)
