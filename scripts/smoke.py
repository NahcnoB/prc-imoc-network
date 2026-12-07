#!/usr/bin/env python3
"""Fast portable functional checks. This is not a full accuracy or speed reproduction."""
from pathlib import Path
import csv,json,math,os,platform,subprocess,time
R=Path(__file__).resolve().parents[1];O=R/'verification/smoke';O.mkdir(parents=True,exist_ok=False);records=[]
def run(name,command,env=None,skip=False):
 start=time.perf_counter();p=subprocess.run([str(x) for x in command],cwd=R,env=env,capture_output=True,text=True)
 (O/(name+'.log')).write_text(p.stdout+p.stderr)
 ok=p.returncode==0 or (skip and p.returncode==77)
 records.append({'name':name,'status':'skipped external EPANET' if p.returncode==77 and skip else 'passed' if ok else 'failed','returncode':p.returncode,'elapsed_including_output_s':time.perf_counter()-start,'command':[str(x).replace(str(R),'.') for x in command]})
 if not ok:raise RuntimeError(name+' failed; see '+str(O/(name+'.log')))
for exe in sorted((R/'build').glob('*_tests')):run(exe.name,[exe],skip=exe.name=='epanet_tests')
run('composition_unit',[R/'experiments/composition_diffusion/build/composition_unit_tests'])
for fluid in ('ng','h2'):
 for topology in ('star','loop'):
  for friction in (0,.01):
   for mode in ('prc','pc'):
    name=f'{fluid}_{topology}_{mode}_f{friction}';out=O/name
    run(name,[R/'experiments/pc_network/harness/network_runner','--fluid',fluid,'--topology',topology,'--m','1','--cfl','1','--mode',mode,'--friction',str(friction),'--end-tau','4','--output-tau','2,4','--out',out])
    m=json.loads((out/'run.json').read_text());audit=json.loads((out/'mass_audit_check.json').read_text())
    assert m['max_boundary_error_pa']<1e-5 and m['max_junction_balance_kg_s']<1e-7
    assert audit['max_global_step_crosscheck_kg']<1e-7
    if mode=='pc':assert m['max_property_stages']==2 and m['total_property_stages']==2*m['steps']
 for mode in ('prc','moc','box'):
  name=f'public_{fluid}_{mode}'
  run(name,[R/'experiments/implicit_comparison/runner','--case',R/'experiments/public_gas_mass_audit/inputs'/fluid,'--method',mode,'--dt','1','--duration','120','--output',O/name])
 for mode in ('prc','moc'):
  name=f'mass_{fluid}_{mode}'
  run(name,[R/'experiments/public_gas_mass_audit/runner_diagnostic','--case',R/'experiments/public_gas_mass_audit/inputs'/fluid,'--method',mode,'--dt','1','--duration','120','--output',O/name,'--audit'])
run('box_algebra',[R/'experiments/implicit_comparison/runner','--case',R/'experiments/public_gas_mass_audit/inputs/ng','--output',O/'box_algebra','--verify'])
for scheme in ('legacy','upwind_rk2','muscl_rk2'):
 env=dict(os.environ,COMPOSITION_SCHEME=scheme)
 name='composition_'+scheme
 run(name,[R/'experiments/composition_diffusion/build/composition_runner','rapid','0',O/name,'forward'],env=env)
 m=next(csv.DictReader((O/name/'summary.csv').open()))
 assert float(m['min_mass'])>0 and float(m['min_y'])>=0 and float(m['max_y'])<=1
 assert float(m['max_fv_H2'])<1e-8 and float(m['max_identity_H2'])<1e-8
for mode in ('FrozenFoot','SharedCellMidpoint','SharedCellPredictorCorrector','MOC'):
 name='periodic_'+mode
 run(name,[R/'experiments/periodic_wave_cost/wave_runner',R/'experiments/periodic_wave_cost/heos.csv',mode,'32','32','1',O/name,'0.1'])
 diag=json.loads((O/name/'diagnostics.json').read_text())
 assert diag['mass_max_percent']<1 and math.isfinite(diag['max_cfl'])
# Reject non-finite output, permitting deliberately empty optional fields only.
for file in O.rglob('*.csv'):
 for row in csv.DictReader(file.open()):
  for value in row.values():
   try:n=float(value)
   except (ValueError,TypeError):continue
   assert math.isfinite(n),(file.name,value)
summary={'status':'passed','environment':{'system':platform.system(),'release':platform.release(),'machine':platform.machine(),'python':platform.python_version()},'tests':records,'tolerances':{'PC_boundary_pa':1e-5,'PC_junction_kg_s':1e-7,'PC_mass_crosscheck_kg':1e-7,'composition_species_residual_kg':1e-8,'composition_split_identity_kg':1e-8},'scope':'full compiled unit suite and short multi-fluid, conservation, composition and comparator functional runs','not_claimed':['all paper trajectories regenerated','all convergence rates reverified','matching historical timing','Linux verified unless run on Linux']}
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print('PASS',len(records),'functional checks; see verification/smoke/summary.json')
