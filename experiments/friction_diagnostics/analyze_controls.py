from pathlib import Path
import json,csv,math
import numpy as np
D=Path(__file__).resolve().parent
OLD=D.parents[2]/'V50_CPP'/'validation/pc_realgas_network_friction_20261015'
def read(folder,taus=(2,4,6,8)):
 a=np.genfromtxt(folder/'fields.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
 pipes=list(csv.DictReader((folder/'pipes.csv').open()))
 return {(t,p['pipe']):a[(abs(a['tau']-t)<1e-8)&(a['pipe']==p['pipe'])] for t in taus for p in pipes},pipes

def errors(f1,f2,taus=(2,4,6,8)):
 a,pipes=read(f1,taus);b,_=read(f2,taus);out=[]
 for t in taus:
  row={'tau':t}
  for var,col in [('p','p_pa'),('M','m_kg_s')]:
   total=0.;length=0.;mx=-1;at={}
   for pipe in pipes:
    aa=a[t,pipe['pipe']];bb=b[t,pipe['pipe']];ratio=(len(bb)-1)//(len(aa)-1)
    assert (len(aa)-1)*ratio==len(bb)-1
    error=aa[col]-bb[col][::ratio];dx=float(pipe['dx_m']);length+=float(pipe['length_m'])
    total+=dx*(np.sum(error**2)-.5*(error[0]**2+error[-1]**2))
    ix=int(np.argmax(abs(error)))
    if abs(error[ix])>mx:mx=float(abs(error[ix]));at=dict(pipe=pipe['pipe'],x=float(aa['x_m'][ix]),endpoint=ix in [0,len(aa)-1])
   row[var+'_rms']=float(np.sqrt(total/length));row[var+'_max']=mx;row[var+'_max_at']=at
  out.append(row)
 return dict(pooled={k:float(np.sqrt(np.mean([r[k]**2 for r in out]))) if k.endswith('rms') else max(r[k] for r in out) for k in ['p_rms','p_max','M_rms','M_max']},per_time=out)
def main():
 rows=[]
 for top,f,cfl in [('star',.01,2),('pipe',.01,2),('star',.01,1),('star',0.,2),('pipe',0.,2)]:
  folders=[D/'runs'/f'linear_{top}_f{f:g}_m{m}_cfl{cfl:g}' for m in [16,32,64]]
  coarse=errors(folders[0],folders[1]);fine=errors(folders[1],folders[2])
  row=dict(eos='analytic affine',topology=top,friction=f,cfl=cfl,triple=[16,32,64],coarse_difference=coarse,fine_difference=fine,orders={k:math.log2(coarse['pooled'][k]/fine['pooled'][k]) for k in fine['pooled']})
  rows.append(row);print(top,f,cfl,row['orders'],flush=True)
 oldfolders=[OLD/'runs'/f'ng_star_pc_m{m}_cfl2' for m in [16,32,64]]
 c=errors(oldfolders[0],oldfolders[1]);f=errors(oldfolders[1],oldfolders[2]);row=dict(eos='HEOS old',topology='star',friction=.01,cfl=2,triple=[16,32,64],coarse_difference=c,fine_difference=f,orders={k:math.log2(c['pooled'][k]/f['pooled'][k]) for k in f['pooled']});rows.append(row);print('old',row['orders'],flush=True)
 replay=errors(D/'runs/heos_star_f0.01_m16_cfl2',oldfolders[0])
 (D/'control_results.json').write_text(json.dumps(dict(rows=rows,heos_replay_difference=replay),indent=2)+'\n');print('replay',replay['pooled'])

if __name__=="__main__": main()
