from pathlib import Path
import json,hashlib,numpy as np,platform,subprocess
from analyze_controls import errors
D=Path(__file__).resolve().parent
original=json.loads((D/'solver_manifest.json').read_text())
for name,h in original.items():assert hashlib.sha256((D/'solver'/name).read_bytes()).hexdigest()==h
modified=[name for name,h in original.items() if hashlib.sha256((D/'solver_linear_drag'/name).read_bytes()).hexdigest()!=h]
assert modified==['src/gas.cpp'],modified
positive=[]
for m in [16,32,64]:
 folder=D/'runs'/f'positive_extrema_m{m}';a=np.genfromtxt(folder/'flow_extrema.csv',delimiter=',',names=True)
 meta=json.loads((folder/'run.json').read_text());assert len(a)==meta['steps']+1
 minimum=float(a['min_M'].min());assert minimum>0
 prior=D/'runs'/f'periodic_shifted_a10000_M50_m{m}'
 e=errors(folder,prior,[2.1,4.3,6.5,7.7]);assert max(e['pooled'].values())==0
 positive.append(dict(m=m,steps=meta['steps'],minimum_all_steps_all_nodes_M=minimum,maximum_all_steps_all_nodes_M=float(a['max_M'].max()),difference_from_prior=e['pooled']))
(D/'positive_flow_check.json').write_text(json.dumps(positive,indent=2)+'\n')
for fn in ['periodic_execution.json','periodic_shifted_execution.json','positive_execution.json']:
 for r in json.loads((D/fn).read_text()):
  cmd=r['command'];p=D/'runs'/r['name']/'periodic_initial.json'
  p.write_text(json.dumps(dict(physical_source='fixed Darcy f=0.01; unchanged solver',topology='periodic single self-loop pipe; demand zero',initial_pressure='p0+A sin(2pi x/L)',amplitude_pa=float(cmd[cmd.index('--initial-amplitude')+1]),uniform_initial_M=float(cmd[cmd.index('--initial-M')+1]),interpretation='Smooth nonsteady initial-value problem; no steady-state, hold-subtraction, or calibration claim. Overrides generic pulse metadata in run.json.'),indent=2)+'\n')
runs=[]
for folder in sorted((D/'runs').iterdir()):
 if not folder.is_dir():continue
 meta=json.loads((folder/'run.json').read_text())
 assert meta['total_property_stages']==2*meta['steps'];assert meta['max_characteristic_residual_kg_s']<1e-8
 fields=np.genfromtxt(folder/'fields.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
 assert np.all(np.isfinite(fields['p_pa'])) and np.all(np.isfinite(fields['m_kg_s']))
 assert len(fields)>0
 runs.append(dict(name=folder.name,steps=meta['steps'],max_characteristic_residual=meta['max_characteristic_residual_kg_s'],model='linear drag diagnostic' if folder.name.startswith('linear_drag') else 'unchanged Darcy or zero-source solver'))
manifest={'scope':'Private R1 diagnostic outputs. No original solver or archived outputs modified. No timing claims.',
 'unchanged_solver_files':len(original),'alternative_source_changed_files':modified,'runs':runs,'python':platform.python_version(),'platform':platform.platform(),
 'compiler':subprocess.run(['c++','--version'],capture_output=True,text=True).stdout.splitlines()[0],
 'files':{str(p.relative_to(D)):{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(D.rglob('*')) if p.is_file() and p.name!='MANIFEST.json' and '__pycache__' not in p.parts}}
(D/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Unchanged solver files:',len(original),'alternative changed:',modified,'run count:',len(runs),'max residual:',max(r['max_characteristic_residual'] for r in runs))
print('Every-step positivity:',positive)
