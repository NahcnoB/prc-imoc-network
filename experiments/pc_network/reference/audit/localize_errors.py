from pathlib import Path
import json,sys
import numpy as np
D=Path(__file__).resolve().parent;W=D.parent.parent
sys.path.insert(0,str(W));import analyze as ana
rows=[]
def zeros(x,y):
 out=list(x[y==0]);j=np.where(y[:-1]*y[1:]<0)[0]
 out.extend(x[i]-y[i]*(x[i+1]-x[i])/(y[i+1]-y[i]) for i in j)
 return np.array(out)
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  for cfl in [.5,1,2,4]:
   ms=[m for m in [8,16,32,64,128] if (W/'runs'/f'{fluid}_{top}_pc_m{m}_cfl{cfl:g}'/'run.json').exists() and (W/'runs'/f'{fluid}_{top}_pc_m{2*m}_cfl{cfl:g}'/'run.json').exists()]
   if not ms:continue
   m=max(ms);a,pipes=ana.read_run(W/'runs'/f'{fluid}_{top}_pc_m{m}_cfl{cfl:g}');b,_=ana.read_run(W/'runs'/f'{fluid}_{top}_pc_m{2*m}_cfl{cfl:g}')
   for tau in ana.taus:
    for v in ['p','M']:
     found=None
     for e,(co,fi,pipe) in enumerate(zip(a[tau],b[tau],pipes)):
      err=co[v]-fi[v][::2];j=int(np.argmax(abs(err)));maxerr=float(abs(err[j]))
      if found is not None and maxerr<=found['abs_self_difference']:continue
      z=zeros(fi['x'],fi['M']);x=float(co['x'][j]);dx=float(pipe['dx_m']);distance=float(np.min(abs(z-x))) if len(z) else None
      Mf=float(fi['M'][2*j]);Mscale=float(np.max(abs(fi['M'])))
      found={'fluid':fluid,'topology':top,'cfl':cfl,'m_coarse':m,'tau':tau,'variable':v,'pipe':pipe['pipe'],'x_m':x,'index':j,'pipe_reaches':len(co['x'])-1,'abs_self_difference':maxerr,'fine_mass_flow_at_max':Mf,'fine_pipe_massflow_max':Mscale,'flow_fraction_of_pipe_max':abs(Mf)/Mscale if Mscale else 0.,'nearest_current_zero_m':distance,'nearest_current_zero_in_coarse_dx':distance/dx if distance is not None else None,'at_endpoint':j in [0,len(co['x'])-1]}
     rows.append(found)
(D/'error_localization.json').write_text(json.dumps(rows,indent=2)+'\n')
for f in ['ng','h2']:
 for top in ['star','loop']:
  for cfl in [.5,2,4]:
   rr=[r for r in rows if r['fluid']==f and r['topology']==top and r['cfl']==cfl and r['variable']=='M'];r=max(rr,key=lambda r:r['abs_self_difference'])
   print(f,top,cfl,'m',r['m_coarse'],'tau',r['tau'],'pipe',r['pipe'],'x',r['x_m'],'M frac',r['flow_fraction_of_pipe_max'],'zero cells',r['nearest_current_zero_in_coarse_dx'],flush=True)
# Reference derivatives on interior points; these are diagnostics, not an order proof.
grad=[]
for f in ['ng','h2']:
 for top in ['star','loop']:
  for m in [16,32,64,128,256]:
   folder=D.parent/'runs'/f'{f}_{top}_m{m}_cfl0.4_tau8'
   if not (folder/'metadata.json').exists():continue
   out={'fluid':f,'topology':top,'m':m}
   for v in ['p','M']:
    for order in [1,2,3]:
     vals=[]
     for tau in [2,4,6,8]:
      a=np.load(folder/f'fields_tau{tau}.npz')
      for e in range(3 if top=='star' else 6):
       x=a[f'x_{e}'];u=a[f'{v}_{e}'];dx=x[1]-x[0]
       vals.append(float(np.max(abs(np.diff(u[4:-4],n=order)/dx**order))))
     out[f'{v}_D{order}_max']=max(vals)
   grad.append(out)
(D/'reference_derivative_diagnostics.json').write_text(json.dumps(grad,indent=2)+'\n')
