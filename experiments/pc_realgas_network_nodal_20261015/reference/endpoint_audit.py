from pathlib import Path
import numpy as np,json
D=Path(__file__).resolve().parent
rows=[]
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  for m in [32,64,128,256]:
   path=D/'runs'/f'{fluid}_{top}_m{m}_cfl0.4_tau8';meta=json.loads((path/'metadata.json').read_text());edges=meta['topology_data']['edges'];pres=meta['topology_data']['pressure_nodes'];nn=meta['topology_data']['nodes']
   for tau in [2,4,6,8]:
    data=np.load(path/f'fields_tau{tau}.npz');pmax=Mmax=rawjump=rawres=traceres=0.
    for e in range(len(edges)):
     pmax=max(pmax,max(abs(data[f'p_{e}'][[0,-1]]-data[f'p_native_{e}'][[0,-1]])))
     Mmax=max(Mmax,max(abs(data[f'M_{e}'][[0,-1]]-data[f'M_native_{e}'][[0,-1]])))
    for v in range(nn):
     conn=[(e,0,1) for e,(s,t,*_) in enumerate(edges) if s==v]+[(e,-1,-1) for e,(s,t,*_) in enumerate(edges) if t==v]
     pp=[data[f'p_native_{e}'][i] for e,i,sg in conn];rawjump=max(rawjump,max(pp)-min(pp))
     if v not in pres:
      rawres=max(rawres,abs(sum(sg*data[f'M_native_{e}'][i] for e,i,sg in conn)))
      traceres=max(traceres,abs(sum(sg*data[f'M_{e}'][i] for e,i,sg in conn)))
    rows.append(dict(fluid=fluid,topology=top,m=m,tau=tau,max_native_trace_p_difference_Pa=float(pmax),max_native_trace_M_difference_kg_s=float(Mmax),max_native_junction_pressure_jump_Pa=float(rawjump),max_native_junction_mass_residual_kg_s=float(rawres),max_trace_junction_mass_residual_kg_s=float(traceres)))
(D/'endpoint_audit.json').write_text(json.dumps(rows,indent=2)+'\n')
for f in ['ng','h2']:
 for t in ['star','loop']:
  z=[r for r in rows if (r['fluid'],r['topology'],r['m'])==(f,t,256)]
  print(f,t,'p',max(r['max_native_trace_p_difference_Pa'] for r in z),'M',max(r['max_native_trace_M_difference_kg_s'] for r in z))
