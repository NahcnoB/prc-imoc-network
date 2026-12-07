from pathlib import Path
import csv,json,shutil,subprocess
D=Path(__file__).resolve().parent;R=D.parents[1];E=R/'evidence/implicit_comparison';B=R/'experiments/public_gas_mass_audit'
plan=json.loads((E/'timing_plan.json').read_text());sc={r['name']:r for r in json.loads((E/'screen_summary.json').read_text())['rows']};rows=[]
for fluid in ['ng','h2']:
 inp=E/'hold_inputs'/fluid
 if not inp.exists():shutil.copytree(B/'inputs'/fluid,inp)
 for file,idcol,valcol in [('boundaries.csv','node_id','value'),('compressor_ratios.csv','compressor_id','pressure_ratio')]:
  p=inp/file;r=list(csv.DictReader(p.open()));first={}
  for x in r:
   first.setdefault(x[idcol],x[valcol]);x[valcol]=first[x[idcol]]
  with p.open('w')as f:w=csv.DictWriter(f,fieldnames=r[0].keys());w.writeheader();w.writerows(r)
 for method in ['box','prc','moc']:
  name=plan['selection'][f'{fluid}_pass_PM_{method}'];dt=sc[name]['dt'];dest=E/'hold'/name
  if not(dest/'nodes.csv').exists():subprocess.run([str(D/'runner'),'--case',str(inp),'--output',str(dest),'--method',method,'--dt',str(dt),'--duration','3600'],check=True)
  nodes=list(csv.DictReader((dest/'nodes.csv').open()));first={};maxp=0;maxobs=0
  for r in nodes:
   k=r['node_id'];first.setdefault(k,float(r['pressure_pa']));e=abs(float(r['pressure_pa'])-first[k]);maxp=max(maxp,e)
   if k in ['2','3','4','5']:maxobs=max(maxobs,e)
  rows.append(dict(name=name,fluid=fluid,method=method,dt_s=dt,duration_s=3600,max_nodal_pressure_drift_pa=maxp,max_observed_nodal_pressure_drift_pa=maxobs,drift_dynamic_reference_excursion_pct=100*maxobs/sc[name]['reference_excursion_pa']))
(E/'hold_summary.json').write_text(json.dumps(dict(scope='Post-screen diagnostic only: identical supplied continuous pressure profiles and mass flows, freeze all external boundary data/compressor ratios at initial values; no reinitialization or compensation. This is spatial initialization adjustment, not an extra pass criterion.',rows=rows),indent=2)+'\n');print(rows)
