"""Recompute historical/original/observer comparisons; excludes timing metrics."""
from pathlib import Path
import json,csv
D=Path(__file__).resolve().parent;R=D.parents[1]/'results/public_gas_mass_audit'
keys=['steps','max_cfl','max_mach','initial_mass_kg','physical_final_kg','physical_max_kg','physical_max_initial_pct','max_nodal_change_pa','checksum','characteristic_residual','junction_residual','compressor_residual_pa','output_linear_quadratic_rms_pa','output_linear_quadratic_max_pa']
def metrics(p):return next(csv.DictReader((p/'timing.csv').open()))
def nodes(p):return [float(r['pressure_pa']) for r in csv.DictReader((p/'nodes.csv').open())]
rows=[]
for c in json.loads((D/'plan.json').read_text())['configs']:
 name=c['name'];hist=D/'baseline'/name;base=R/(name+'_noaudit');obs=R/name
 h,b,o=map(nodes,[hist,base,obs]);assert len(h)==len(b)==len(o)
 hm,bm,om=map(metrics,[hist,base,obs])
 row=dict(name=name,historical_node_max_difference_pa=max(abs(x-y) for x,y in zip(h,b)),observer_node_max_difference_pa=max(abs(x-y) for x,y in zip(b,o)),nodes_byte_identical=(base/'nodes.csv').read_bytes()==(obs/'nodes.csv').read_bytes(),historical_numerical_metric_differences={k:float(bm[k])-float(hm[k]) for k in keys},observer_numerical_metric_differences={k:float(om[k])-float(bm[k]) for k in keys})
 assert row['historical_node_max_difference_pa']==row['observer_node_max_difference_pa']==0 and row['nodes_byte_identical']
 assert all(v==0 for field in ['historical_numerical_metric_differences','observer_numerical_metric_differences'] for v in row[field].values())
 rows.append(row)
(D/'invariance.json').write_text(json.dumps(rows,indent=2)+'\n');print('PASSED',len(rows),'historical/original/observer comparisons')
