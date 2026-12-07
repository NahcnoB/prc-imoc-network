#!/usr/bin/env python3
"""Exercise standalone reproduction entrypoints in a fresh package copy."""
from pathlib import Path
import hashlib,importlib.util,json,os,subprocess,sys,time
R=Path(__file__).resolve().parents[1];O=R/'verification/workflows';O.mkdir(parents=True,exist_ok=False);records=[]
def run(name,args):
 begin=time.perf_counter();result=subprocess.run([str(v) for v in args],cwd=R,env=dict(os.environ,PYTHON=sys.executable),text=True,capture_output=True)
 (O/(name+'.log')).write_text(result.stdout+result.stderr);records.append(dict(name=name,returncode=result.returncode,elapsed_s_not_benchmark=time.perf_counter()-begin))
 if result.returncode:raise RuntimeError(name+' failed; see verification/workflows/'+name+'.log')
run('sourcefree_reproduce',[sys.executable,R/'experiments/pc_realgas_network_nodal_20261015/reproduce.py','--out',O/'sourcefree','--level','smoke'])
# Same archived baseline and checks used by the full composition analysis.
baseline=json.loads((R/'evidence/composition_diffusion/source_hashes_before.json').read_text())
for relative,expected in baseline.items():
 assert hashlib.sha256((R/'experiments/pc_network/solver'/relative).read_bytes()).hexdigest()==expected
 if relative!='src/gas_composition.cpp':assert hashlib.sha256((R/'experiments/composition_diffusion/solver'/relative).read_bytes()).hexdigest()==expected
records.append(dict(name='composition_baseline_dependencies',returncode=0,files=len(baseline)))
for family in ('friction_regularization','friction_travelling'):run(family+'_build',['sh',R/'experiments'/family/'build.sh'])
run('regularization_m16',[sys.executable,R/'experiments/friction_regularization/run.py','--grids','16','--eps','0,25'])
p=R/'experiments/friction_travelling/run.py';spec=importlib.util.spec_from_file_location('travelling_workflow',p);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
for eps in (0,25,150):module.one(eps,16)
module.one(0,16,0,'standing_invariance_m16')
import numpy as np
left=np.genfromtxt(R/'results/friction_regularization/eps0_m16/fields.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
right=np.genfromtxt(R/'results/friction_travelling/standing_invariance_m16/fields.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
assert len(left)==len(right)
delta={k:float(np.max(np.abs(left[k]-right[k]))) for k in ('tau','p_pa','m_kg_s')}
assert delta['tau']<1e-12 and delta['p_pa']<1e-6 and delta['m_kg_s']<1e-8
records.append(dict(name='travelling_m16_and_zero_factor_invariance',returncode=0,epsilon_values=[0,25,150],delta=delta))
(O/'summary.json').write_text(json.dumps(dict(status='passed',records=records,scope='standalone entrypoints and source guards; short registered-grid runs, not full convergence/timing reproduction'),indent=2)+'\n')
print('PASS standalone workflow checks; see verification/workflows/summary.json')
