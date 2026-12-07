from pathlib import Path
import json,csv,math,hashlib
D=Path(__file__).resolve().parent;R=D.parents[1]/'results/public_gas_mass_audit'
plan=json.loads((D/'plan.json').read_text());local=json.loads((D/'local_sensitivity_plan.json').read_text())
def read_nodes(p):
 out={}
 for r in csv.DictReader(p.open()):
  if r['node_id'] not in ['2','3','4','5']:continue
  t=float(r['time_s']);tick=round(t/60)*60;assert abs(t-tick)<1e-6
  key=(tick,r['node_id']);assert key not in out;out[key]=float(r['pressure_pa'])
 return out
refs={f:read_nodes(D/'reference'/f/'nodes.csv') for f in ['ng','h2']};den={}
for f,ref in refs.items():den[f]=math.sqrt(math.fsum((p-ref[(0.,node)])**2 for (t,node),p in ref.items())/len(ref))
rows=[];pipe_rows=[]
for cfg in plan['configs']+local['configs']:
 name=cfg['name'];folder=R/name
 if not (folder/'audit_check.json').exists():continue
 check=json.loads((folder/'audit_check.json').read_text());ps=list(csv.DictReader((folder/'pipe_summary.csv').open()));tim=next(csv.DictReader((folder/'timing.csv').open()));values=read_nodes(folder/'nodes.csv');ref=refs[cfg['fluid']]
 assert values.keys()==ref.keys() and len(values)==5764
 errors=[values[k]-ref[k] for k in ref];rms=math.sqrt(math.fsum(e*e for e in errors)/len(errors));maximum=max(map(abs,errors));worst=max(ps,key=lambda p:float(p['max_initial_pct']));worst_exc=max(ps,key=lambda p:float(p['max_excursion_pct']))
 Dref=den[cfg['fluid']];sens=local['references'][cfg['fluid']]
 nrms=rms/Dref;nm=maximum/Dref
 irms=(rms+sens['rms_sensitivity_pa']+float(tim['output_linear_quadratic_rms_pa']))/Dref
 imax=(maximum+sens['maximum_sensitivity_pa_rounded_up']+float(tim['output_linear_quadratic_max_pa']))/Dref
 row=dict(name=name,fluid=cfg['fluid'],method=cfg['method'],dt=cfg['dt'],steps=int(tim['steps']),last_step=check['last_step_s'],initial_mass_kg=check['initial_mass_kg'],global_residual_max_kg=check['max_global_cumulative_kg'],global_initial_pct=check['global_initial_pct'],worst_pipe=worst['pipe'],worst_pipe_initial_pct=float(worst['max_initial_pct']),worst_pipe_max_residual_kg=float(worst['max_abs_cumulative_residual_kg']),worst_pipe_excursion_pct=float(worst['max_excursion_pct']),max_excursion_pct_all_pipes=float(worst_exc['max_excursion_pct']),worst_pipe_throughput_pct=float(worst['max_throughput_pct']),D_pa=Dref,pressure_rms_pa=rms,pressure_max_pa=maximum,pressure_rms_pct=100*nrms,pressure_max_pct=100*nm,pressure_sensitivity_inflated_rms_pct=100*irms,pressure_sensitivity_inflated_max_pct=100*imax,pass_pressure=nrms<=.005 and nm<=.02,pass_pressure_sensitivity=irms<=.005 and imax<=.02,pass_global_mass=check['global_initial_pct']<=.1,pass_local_mass=float(worst['max_initial_pct'])<=.1,max_global_step_closure_error_kg=check['max_global_step_closure_error_kg'],final_junction_integral_kg=check['final_junction_integral_kg'],junction_absolute_integral_kg=check['junction_absolute_integral_kg'],max_cell_pipe_telescoping_error_kg=check['max_cell_pipe_telescoping_error_kg'])
 row['pass_local_pressure_and_mass']=row['pass_pressure'] and row['pass_local_mass'];rows.append(row)
 for p in ps:pipe_rows.append(dict(case=name,**{k:(v if k=='pipe' else float(v)) for k,v in p.items()}))
 print(name,'P',row['pass_pressure'],'local',row['pass_local_mass'],'global%',row['global_initial_pct'],'pipe%',row['worst_pipe_initial_pct'],'pressure%',row['pressure_rms_pct'],row['pressure_max_pct'])
for fn,rr in [('summary.csv',rows),('pipe_summary_all.csv',pipe_rows)]:
 with (D/fn).open('w') as f:w=csv.DictWriter(f,fieldnames=rr[0].keys());w.writeheader();w.writerows(rr)
(D/'summary.json').write_text(json.dumps(dict(denominator=den,rows=rows,pipe_rows=pipe_rows,scope='Global PM unchanged; local0.1% is exploratory sensitivity. Pressure errors use original independent finest reference and minute samples. Sensitivity-inflated errors are not rigorous error bounds.'),indent=2)+'\n')
