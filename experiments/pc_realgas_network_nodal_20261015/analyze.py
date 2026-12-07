from pathlib import Path
import json,csv,math,sys
import numpy as np
w=Path(__file__).resolve().parent
taus=[2.,4.,6.,8.]
def read_run(folder):
    a=np.genfromtxt(folder/'fields.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
    pipes=list(csv.DictReader((folder/'pipes.csv').open()))
    fields={}
    for t in taus:
        fields[t]=[]
        for e,p in enumerate(pipes):
            z=a[(abs(a['tau']-t)<1e-8)&(a['pipe']==p['pipe'])]
            assert len(z)==int(p['reaches'])+1
            fields[t].append({'x':z['x_m'],'p':z['p_pa'],'M':z['m_kg_s']})
    return fields,pipes
def read_reference(fluid,topology,m,cfl=.4):
    folder=w/'reference/runs'/f'{fluid}_{topology}_m{m}_cfl{cfl:g}_tau8'
    out={}
    for t in taus:
        a=np.load(folder/f'fields_tau{t:g}.npz')
        out[t]=[{'x':a[f'x_{e}'],'p':a[f'p_{e}'],'M':a[f'M_{e}']} for e in range(3 if topology=='star' else 6)]
    return out
def error(fields,ref,pipes):
    out=[]
    for t in taus:
        sums={'p':0.,'M':0.};maxes={'p':0.,'M':0.};ends={'p':0.,'M':0.};length=0
        for a,b,pipe in zip(fields[t],ref[t],pipes):
            ratio=(len(b['x'])-1)//(len(a['x'])-1)
            assert len(b['x'])-1==ratio*(len(a['x'])-1) and ratio>=1
            assert np.max(abs(a['x']-b['x'][::ratio]))<1e-7
            dx=float(pipe['dx_m']);length+=float(pipe['length_m'])
            for v in ['p','M']:
                e=a[v]-b[v][::ratio]
                sums[v]+=dx*(float(np.sum(e**2))-.5*(e[0]**2+e[-1]**2))
                maxes[v]=max(maxes[v],float(np.max(abs(e))))
                for j,node in [(0,pipe['start']),(-1,pipe['end'])]:
                    if node.startswith('J'):ends[v]=max(ends[v],float(abs(e[j])))
        out.append({'tau':t,**{v+'_rms':float(np.sqrt(sums[v]/length)) for v in sums},**{v+'_max':maxes[v] for v in maxes},**{v+'_junction_max':ends[v] for v in ends}})
    pooled={k:float(np.sqrt(np.mean([r[k]**2 for r in out]))) if k.endswith('rms') else max(r[k] for r in out) for k in out[0] if k!='tau'}
    return dict(pooled=pooled,per_time=out)
def main():
    kind=sys.argv[1] if len(sys.argv)>1 else 'self'
    refm=int(sys.argv[2]) if len(sys.argv)>2 else 64
    metrics=[]
    for fluid in ['ng','h2']:
      for top in ['star','loop']:
       for mode in ['pc','prc']:
        for cfl in ([.5,1,2,4] if mode=='pc' else [1]):
         group=[]
         for m in [1,2,4,8,16,32,64,128,256]:
            folder=w/'runs'/f'{fluid}_{top}_{mode}_m{m}_cfl{cfl:g}'
            if not (folder/'run.json').exists():continue
            if kind!='self' and m>refm:continue
            a,pipes=read_run(folder)
            if kind=='self':
                nextfolder=w/'runs'/f'{fluid}_{top}_{mode}_m{m*2}_cfl{cfl:g}'
                if not (nextfolder/'run.json').exists():continue
                b,_=read_run(nextfolder)
            else:b=read_reference(fluid,top,refm)
            row={'fluid':fluid,'topology':top,'mode':mode,'cfl':cfl,'m':m,**error(a,b,pipes)}
            group.append(row)
         for i,row in enumerate(group):
            if i:row['order']={k:math.log2(group[i-1]['pooled'][k]/row['pooled'][k]) for k in row['pooled']}
            metrics.append(row)
         if group:print(fluid,top,mode,cfl,group[-1]['m'],json.dumps(group[-1].get('order',{})),flush=True)
    (w/f'metrics_{kind}.json').write_text(json.dumps(metrics,indent=2)+'\n')
    with (w/f'metrics_{kind}.csv').open('w') as f:
      rows=[{**{k:r[k] for k in ['fluid','topology','mode','cfl','m']},**r['pooled'],**{'order_'+k:v for k,v in r.get('order',{}).items()}} for r in metrics]
      writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
      writer.writeheader();writer.writerows(rows)
if __name__=='__main__':main()
