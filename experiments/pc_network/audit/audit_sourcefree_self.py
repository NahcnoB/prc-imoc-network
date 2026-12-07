"""Read older source-free raw runs; save newly computed self-orders only here."""
from pathlib import Path
import json,csv,math,hashlib,runpy
D=Path(__file__).resolve().parent;s=runpy.run_path(str(D/'audit_network_results.py'));load=s['load'];norm=s['norm'];OLD=s['OLD'];ready=s['ready']
rows=[];hashes={}
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  for cfl in [.5,1.,2.,4.]:
   triple=[16,32,64] if cfl<=1 else [32,64,128];states=[];geoms=[]
   for m in triple:
    path=OLD/'runs'/f'{fluid}_{top}_pc_m{m}_cfl{cfl:g}';meta=ready(path);assert meta, str(path)
    # Old harness had f=0 embedded in source; old run metadata does not carry f.
    a,g=load(path);states.append(a);geoms.append(g)
    for name in ['fields.csv','pipes.csv','run.json']:
     p=path/name;hashes[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
   a=norm(states[0],states[1],geoms[0]);b=norm(states[1],states[2],geoms[1]);order={k:math.log2(a['pooled'][k]/b['pooled'][k]) for k in b['pooled']}
   rows.append({'fluid':fluid,'topology':top,'nominal_CFL':cfl,'Darcy_friction':0.,'triple':triple,'coarse_difference':a,'fine_difference':b,'self_order':order})
for p in [OLD/'harness/network_runner.cpp',D.parent/'solver/src/gas.cpp']:
 hashes[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
obj={'definition':'r_self=log2(||U_m-U_2m||/||U_2m-U_4m||), length-weighted trapezoidal nodal RMS and direct sampled maximum across tau2,4,6,8; exact nested points, separate incident mass-flow traces. Raw source-free files were read only.','rows':rows,'source_and_raw_sha256':hashes}
(D/'sourcefree_self_for_table.json').write_text(json.dumps(obj,indent=2)+'\n')
flat=[{k:r[k] for k in ['fluid','topology','nominal_CFL','Darcy_friction']}|{'m0':r['triple'][0],'m1':r['triple'][1],'m2':r['triple'][2]}|{'r_self_'+k:v for k,v in r['self_order'].items()} for r in rows]
with (D/'sourcefree_self_for_table.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(flat[0]));w.writeheader();w.writerows(flat)
for r in rows:print('SOURCEFREE_SELF',r['fluid'],r['topology'],r['nominal_CFL'],r['triple'],{k:round(v,4) for k,v in r['self_order'].items()},flush=True)
