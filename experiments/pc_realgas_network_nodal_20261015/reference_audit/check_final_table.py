"""Independent main-table recomputation from completed PC and SAT reference files."""
from pathlib import Path
import json,math,sys
import numpy as np
D=Path(__file__).resolve().parent;W=D.parent
ns={'__file__':str(D/'audit_self_metrics.py')}
exec((D/'audit_self_metrics.py').read_text().split('rows=[];max_rel_formula=0')[0],ns)
a=ns['production'];norm=ns['independent_error'];load=ns['load']
rows=[]
for f in ['ng','h2']:
 for top in ['star','loop']:
  refs={m:a.read_reference(f,top,m) for m in [128,256]}
  for cfl in [.5,1,2,4]:
   ms=[16,32] if cfl<=1 else [64,128];ee=[]
   for m in ms:
    folder=W/'runs'/f'{f}_{top}_pc_m{m}_cfl{cfl:g}'
    fields,pipes=load(folder);ee.append(norm(fields,refs[256],pipes))
   # Restrict the reference difference to exactly the finest PC coordinates.
   b={t:[{v:np.asarray(refs[128][t][i][v])[::128//ms[-1]] for v in ['x','p','M']} for i in range(len(pipes))] for t in a.taus}
   sens=norm(b,refs[256],pipes)
   rr={'fluid':f,'topology':top,'nominal_cfl':cfl,'m_coarse':ms[0],'m_fine':ms[1],
       'coarse_errors':ee[0],'fine_errors':ee[1],
       'order':{k:math.log2(ee[0]['pooled'][k]/ee[1]['pooled'][k]) for k in ee[0]['pooled']},
       'reference_128_to_256_change':sens,
       'reference_change_percent_of_fine_PC':{k:100*sens['pooled'][k]/ee[1]['pooled'][k] for k in sens['pooled']}}
   rows.append(rr);print(f,top,cfl,{k:round(v,5) for k,v in rr['order'].items()},'sens%',max(rr['reference_change_percent_of_fine_PC'][k] for k in ['p_rms','p_max','M_rms','M_max']),flush=True)
(D/'final_table_independent.json').write_text(json.dumps(rows,indent=2)+'\n')
