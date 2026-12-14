"""Paired water transient comparison, standard library only. Run from folder containing this file."""
import os,sys,subprocess,time,random,hashlib,json,math,csv,shutil
from pathlib import Path
from statistics import median,quantiles
from functools import lru_cache
from itertools import product
base=0.011461894363375785
eval_dt=base/8
events={'slow':5.,'fast':0.5,'hold':0.}
methods=['prc','comp']
cfllist=[1,2,4,8,16,32,64]
fixed={'slow':16,'fast':2}
reps=20
monitors=['JUNCTION-30','JUNCTION-16','JUNCTION-20','JUNCTION-45','JUNCTION-90']
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):
 os.environ[k]='1'
data=Path('reference')
out=Path(os.environ.get('WATER_OUT','results'))
out.mkdir(exist_ok=True)
library=Path(os.environ.get("V50_EPANET_LIBRARY","deps/libepanet2.dylib")).resolve()
def digest(path):
 return hashlib.sha256(path.read_bytes()).hexdigest()
def loadcsv(path):
 with open(path,newline='') as h:return list(csv.DictReader(h))
def writecsv(path,rows):
 with open(path,'w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def verify():
 orig=json.loads((data/'original_hashes.json').read_text())
 for ev,g in product(fixed,[2,4]):assert digest(data/f'{ev}_{g}.csv')==orig[f'references/moc_galigned{g}_cfl1_{ev}/native_heads.csv']
 assert digest(Path('inputs/TNET3.inp'))=='235a6a943d6dacf9d60c8215bbace1eac9e40fee50ead27fd2075a72c968f9c0'
 assert sum(int(x['reaches']) for x in loadcsv('inputs/grid1.csv'))==2507
def unpack(heads):
 with heads.open() as h:
  rows=csv.reader(h)
  assert next(rows)==['time_s',*monitors]
  vals=list(zip(*[list(map(float,v)) for v in rows]))
 assert vals[0][0]==0 and vals[0][-1]==20 and all(a<b for a,b in zip(vals[0],vals[0][1:]))
 assert all(math.isfinite(y) for col in vals for y in col)
 return vals
def interpolate(vals):
 t,*ys=vals
 # Evaluate on historical 0, dt0/8, ..., 20 grid using one common linear reconstruction.
 yout=[[] for _ in ys]
 j=0
 for i in range(math.ceil(20/eval_dt)+1):
  z=min(20.,i*eval_dt)
  while t[j+1]<z:j+=1
  r=(z-t[j])/(t[j+1]-t[j])
  for y,outcol in zip(ys,yout):outcol.append(y[j]+r*(y[j+1]-y[j]))
 return yout
@lru_cache(None)
def reference(ev,grid):
 v=unpack(data/f'{ev}_{grid}.csv')
 return v,interpolate(v)
def score(ev,heads,grid=4):
 ref,refi=reference(ev,grid)
 y=unpack(heads);yi=interpolate(y)
 tol={'slow':.02,'fast':.05}[ev];rows=[]
 for j,n in enumerate(monitors):
  r=ref[j+1];p=y[j+1]
  amp=max(abs(v-r[0]) for v in r)
  gate=max(.01,tol*amp)
  err=[a-b for a,b in zip(yi[j],refi[j])]
  rms=math.sqrt(math.fsum(v*v for v in err)/len(err));mx=abs(max(p)-max(r));mn=abs(min(p)-min(r))
  worst=max(rms,mx,mn)
  rows.append(dict(probe=n,amplitude_m=amp,gate_m=gate,rms_m=rms,peak_m=mx,trough_m=mn,pointwise_max_m=max(map(abs,err)),fraction=worst/gate,limiter=('rms' if worst==rms else 'peak' if worst==mx else 'trough')))
 return rows
def key(e,m,c):return f'{e}_{m}_{c}'
def execute(folder,ev,m,c,grid='grid1.csv',dt=None):
 folder.parent.mkdir(exist_ok=True,parents=True)
 if folder.exists():raise FileExistsError(folder)
 if dt is None:dt=base*c
 cmd=['./solver/water','inputs/TNET3.inp',str(folder),str(library),'inputs/'+grid,m,str(dt),'20',str(dt),str(events[ev]),'1','0','steady_t0']
 t0=time.monotonic()
 res=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=240)
 print(folder,res.returncode,round(time.monotonic()-t0,3),res.stdout.strip()[-180:],flush=True)
 folder.mkdir(exist_ok=True)
 if res.returncode:
  (folder/'status.log').write_text(res.stdout)
  return False
 return True
def result(folder):
 t=loadcsv(folder/'timing.csv')[0]
 return dict(inclusive_s=float(t['setup_seconds'])+float(t['integration_seconds']),integrate_s=float(t['integration_seconds']),setup_s=float(t['setup_seconds']),node_residual=float(t['max_node_residual_m3s']),max_cfl=float(t['max_cfl']),steps=int(t['steps']),min_pressure_head_m=float(t['min_pressure_head_m']),whole_deviation_m=float(t['max_whole_grid_head_deviation_m']))
def describe(e,m,c):
 return out/'screen'/key(e,m,c)
def screen():
 for e in ['hold','slow','fast']:
  for j,c in enumerate(cfllist):
   for m in methods[::(-1 if j%2 else 1)]:
    if e!='hold' and not (describe('hold',m,c)/'timing.csv').exists():continue
    execute(describe(e,m,c),e,m,c)
def analyse():
 hrows=[];runs=[];probes=[]
 for m,c in product(methods,cfllist):
  f=describe('hold',m,c)
  if (f/'timing.csv').exists():
   rr=result(f);hrows.append(dict(method=m,cfl=c,**rr))
   if rr['whole_deviation_m']>.001:raise ValueError('Unforced 1 mm test failed on '+str(f))
  else:print('FAILED HOLD',f,flush=True);continue
  for e in fixed:
   f=describe(e,m,c)
   if not (f/'timing.csv').exists():print('FAILED EVENT',f,flush=True);continue
   rr=result(f);assert abs(rr['max_cfl']-c)<1e-8
   vals=score(e,f/'native_heads.csv');sens=score(e,f/'native_heads.csv',2)
   for v in vals:probes.append(dict(event=e,method=m,cfl=c,**v))
   w=max(vals,key=lambda v:v['fraction'])
   gr2=max(v['fraction'] for v in sens)
   runs.append(dict(event=e,method=m,cfl=c,dt_s=c*base,passed=w['fraction']<=1,worst_fraction=w['fraction'],coarse_fraction=gr2,limiter=w['probe']+'/'+w['limiter'],pooled_rms_m=math.sqrt(math.fsum(v['rms_m']**2 for v in vals)/5),peak_err_m=max(v['peak_m'] for v in vals),trough_err_m=max(v['trough_m'] for v in vals),pointwise_max_m=max(v['pointwise_max_m'] for v in vals),**rr))
 writecsv(out/'hold.csv',hrows)
 writecsv(out/'screen.csv',runs);writecsv(out/'probes.csv',probes)
 plan=[]
 for e in fixed:
  selected={m:min((r for r in runs if r['method']==m and r['event']==e and r['passed']),key=lambda r:r['inclusive_s'])['cfl'] for m in methods}
  plan.append(dict(event=e,condition='matched',**selected))
  plan.append(dict(event=e,condition='fixed',prc=fixed[e],comp=fixed[e]))
 print('Selected',plan,flush=True)
 writecsv(out/'selection.csv',plan)
 return plan
def blocks(plan):
 sets=[(e,c) for e in fixed for c in cfllist]
 for j in range(reps):
  seq=sets[:];random.Random(13122026+j).shuffle(seq)
  for e,c in seq:
   for m in methods[::(-1 if (j+(e=='fast')+cfllist.index(c))%2 else 1)]:
    if (describe(e,m,c)/'timing.csv').exists():yield j,e,m,c
def timing(plan):
 for e,m,c in sorted(set((e,m,c) for j,e,m,c in blocks(plan))):
  assert execute(out/'warmup'/key(e,m,c),e,m,c)
 for j,e,m,c in blocks(plan):
  target=out/'paired'/str(j)/key(e,m,c)
  assert execute(target,e,m,c)
  assert digest(target/'native_heads.csv')==digest(describe(e,m,c)/'native_heads.csv')
def summarize(plan):
 rt={};summary=[];raw=[]
 for i,(j,e,m,c) in enumerate(blocks(plan)):
  f=out/'paired'/str(j)/key(e,m,c)
  assert digest(f/'native_heads.csv')==digest(describe(e,m,c)/'native_heads.csv')
  v=result(f);raw.append(dict(order=i,event=e,block=j,method=m,cfl=c,**v))
  rt[j,e,m,c]=v['inclusive_s']
 runs=loadcsv(out/'screen.csv')
 for r in runs:
  x=[rt[j,r['event'],r['method'],int(r['cfl'])] for j in range(reps)]
  r['median_s']=median(x)
  r['q1_s'],_,r['q3_s']=quantiles(x,n=4,method='inclusive')
 writecsv(out/'medians.csv',runs)
 for row in plan:
  if row['condition']=='matched':
   for m in methods:row[m]=int(min((r for r in runs if r['event']==row['event'] and r['method']==m and r['passed']=='True'),key=lambda r:r['median_s'])['cfl'])
 for p in plan:
  e=p['event'];a=p['prc'];b=p['comp']
  x=[rt[j,e,'prc',a] for j in range(reps)];y=[rt[j,e,'comp',b] for j in range(reps)]
  z=[v/u for u,v in zip(x,y)]
  q1,med,q3=quantiles(z,n=4,method='inclusive')
  row=dict(event=e,criterion=p['condition'],prc_cfl=a,comp_cfl=b,prc_median_s=median(x),comp_median_s=median(y),comp_over_prc=med,q1=q1,q3=q3,prc_wins=sum(v>1 for v in z),blocks=reps)
  summary.append(row);print(row,flush=True)
 writecsv(out/'timings.csv',raw);writecsv(out/'comparison.csv',summary)
if __name__=='__main__':
 verify()
 phases=sys.argv[1:] or ['screen','time']
 if 'reference' in phases:
  for grid,dt in [(2,0.0038206314544585954),(4,0.0019103157272292977)]:
   for e in fixed:
    fn=out/'references'/f'{e}_{grid}';assert execute(fn,e,'moc',1,f'grid_aligned{grid}.csv',dt)
    x=unpack(fn/'native_heads.csv');y=unpack(data/f'{e}_{grid}.csv')
    assert len(x[0])==len(y[0])
    print('ref reproduction max difference',max(abs(u-v) for a,b in zip(x,y) for u,v in zip(a,b)))
 if 'screen' in phases:screen()
 if set(phases)&{'screen','time','analyse'}:
  selected=analyse()
  if 'time' in phases:timing(selected)
  if set(phases)&{'time','analyse'}:summarize(selected)

