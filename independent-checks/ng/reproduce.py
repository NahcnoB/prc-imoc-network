"""Re-score fixed NG histories. Python 3.9+, stdlib only. No retiming or hydraulic changes."""
from pathlib import Path
import math,csv,gzip,json
from statistics import median,quantiles
root=Path(__file__).resolve().parent
data=root/'data'; output=root/'results';output.mkdir(exist_ok=True)
db=json.loads((data/'records.json').read_text()); cases=db['cases'];sens=db['sens']
with gzip.open(data/'pressures.csv.gz','rt') as f:
 rows=csv.reader(f); names=next(rows); cols=dict(zip(names,zip(*([float(v) for v in row] for row in rows))))
N=len(cols['time_s'])
assert N==5764 and all(t==60*(i//4) and n==2+i%4 for i,(t,n) in enumerate(zip(cols['time_s'],cols['node'])))
def rms(a):
 a=list(a)
 return math.sqrt(math.fsum(x*x for x in a)/len(a))
def minus(a,b):return [x-y for x,y in zip(a,b)]
def dist(a,b):return rms(minus(a,b))
def save(n,seq):
 with (output/n).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=seq[0].keys());w.writeheader();w.writerows(seq)
def rich(x,y,z):
 q=math.log2(dist(x,y)/dist(y,z))
 return q,[f+(f-c)/(2**q-1) for f,c in zip(z,y)]
g0,g1,g2,g3=[cols['g'+v] for v in ('3125','15625','078125','0390625')]
q,ex=rich(g1,g2,g3);q_old,ex_old=rich(g0,g1,g2)
rk=cols['rk4_78.125']
refs={'GTS':g3,'Richardson':ex,'RK4':rk}
den=rms(v-g3[i%4] for i,v in enumerate(g3))
rguard=sens['rms_sensitivity_pa']; mguard=sens['maximum_sensitivity_pa_rounded_up']
assert abs(rguard-dist(g3,ex))<1e-5
print('Richardson q, q(previous), scale, RMS/peak allowances in Pa',q,q_old,den,rguard,mguard)
def summary(a,b):
 err=minus(a,b);i=max(range(N),key=lambda j:abs(err[j]))
 return dict(rms_pa=rms(err),max_pa=abs(err[i]),max_t=int(cols['time_s'][i]),max_node=int(cols['node'][i]),bias_pa=math.fsum(err)/N)
checks=[]
for n,x,y in [('GTS - Richardson',g3,ex),('GTS - RK4',g3,rk),('Richardson - RK4',ex,rk),('previous - latest Richardson',ex_old,ex),('RK4 156.25 - 78.125 m',cols['rk4_156.25'],rk),('RK4 78.125 m time step',rk,cols['rk4_78.125_dt2'])]:
 st=summary(x,y);checks.append(dict(pair=n,**st));print(n,*[round(v,5) for v in st.values()])
save('references.csv',checks)
fine=[dict(grid=k,reference=n,**summary(cols[k],z)) for k in cols if k.startswith('dt') for n,z in refs.items()]
save('refinement.csv',fine)
print('PRC 250 m, 1.25 s',[(a['reference'],a['rms_pa'])for a in fine if a['grid']=='dt1.25_dx250'])
methods=['prc','yow','box']
hours=[6,7,18,19]
metrics=[];stats={};events=[]
for c in cases:
 k=c['id']
 assert abs(c['excursion_pa']-den)<1e-6
 l,quad=cols[k+'L'],cols[k+'Q']
 iz=summary(l,quad)
 assert abs(iz['rms_pa']-c['output_interp_rms_pa'])<1e-6 and abs(iz['max_pa']-c['output_interp_max_pa'])<1e-6
 for name,ref in refs.items():
  for align,x,orig in [('L',l,'pressure'),('Q',quad,'quadratic')]:
   st=summary(x,ref)
   if name=='GTS':
    assert abs(st['rms_pa']-c[orig]['rms'])<1e-6 and abs(st['max_pa']-c[orig]['maximum'])<1e-6
   err=minus(x,ref)
   ev={str(h)+'h_pa':err[240*h] for h in hours}
   intervals={}
   for t in [0,1,5,10,30]:
    vals=[err[240*h+d*4] for h in hours for d in range(-t,t+1)]
    intervals['rms_plusminus_'+str(t)+'min_pa']=rms(vals)
   events.append(dict(case=k,reference=name,align=align,**ev,**intervals,**st))
   if align!='L':continue
   record=dict(case=k,reference=name,method=c['method'],cfl=c['cfl'],dt_s=c['dt_s'],steps=c['steps'],median_ms=median(c['ms']),global_pct=c['trap_global_pct'],pipe_pct=c['trap_pipe_pct'],**st)
   for rule,dr,dm in [('guarded',rguard+iz['rms_pa'],mguard+iz['max_pa']),('raw',0,0),('alignment_only',iz['rms_pa'],iz['max_pa']),('reference_only',rguard,mguard)]:
    rr=100*(st['rms_pa']+dr)/den;mm=100*(st['max_pa']+dm)/den
    record[rule+'_rms_pct']=rr;record[rule+'_max_pct']=mm;record[rule+'_tau']=max(rr,mm/4)
    if rule=='guarded' and name=='GTS':
     assert abs(c['pressure_guarded_percent']['rms']-rr)<1e-9 and abs(c['pressure_guarded_percent']['maximum']-mm)<1e-9
   metrics.append(record);stats[name,k]=record
save('all_errors.csv',metrics);save('events_signed.csv',events)
tt={c['id']:c['ms'] for c in cases}
def choose(name,rule,criterion,tau):
 def eligible(v):
  if criterion=='CFL1':return v['cfl']==1
  if v[rule+'_tau']>tau:return False
  if criterion=='P':return True
  if v['global_pct']>.1:return False
  return criterion=='PM_G' or v['pipe_pct']<=.1
 sel={}
 for m in methods:
  sel[m]=min((v for v in metrics if v['reference']==name and v['method']==m and eligible(v)),key=lambda v:v['median_ms'],default=None)
 return sel
def pair(sel):
 best=sel['prc'];res={}
 for m in methods:
  v=sel[m];key=m+'_'
  for f in ['case','cfl','dt_s','median_ms','rms_pa','max_pa','global_pct','pipe_pct','guarded_rms_pct','guarded_max_pct']:
   res[key+f]=v[f] if v else None
  if m=='prc':continue
  vals=[None]*4
  if v and best:
   ratios=[y/x for x,y in zip(tt[best['case']],tt[v['case']])]
   q1,med,q3=quantiles(ratios,n=4,method='inclusive')
   vals=[med,q1,q3,sum(z>1 for z in ratios)]
  for a,b in zip(('ratio','q1','q3','prc_wins'),vals):res[key+a]=b
 return res
paper={(z['rule'],z['condition'],'yow' if z['comparator']=='compensated iMOC' else 'box'):z for z in csv.DictReader((root.parent/'comparison/implicit_comparison.csv').open()) if z['gas']=='ng'}
checked=0
gates=[]
for name in refs:
 for rule in ['guarded','raw','alignment_only','reference_only']:
  for tau in [.5,.3]:
   for kind in ['P','PM_G','PM_P','CFL1']:
    if kind=='CFL1' and tau!=.5:continue
    sel=choose(name,rule,kind,tau)
    row=dict(reference=name,rule=rule,tau_pct=tau,criterion=kind,**pair(sel));gates.append(row)
    if name=='GTS' and rule in ('raw','guarded') and tau==.5:
     for m in methods[1:]:
      baseline=paper[rule,kind,m]
      assert float(baseline['prc_cfl'])==sel['prc']['cfl'] and float(baseline['comp_cfl'])==sel[m]['cfl']
      assert abs(row[m+'_ratio']-float(baseline['paired_median']))<1e-10;checked+=1
    if rule in ('guarded','raw')and(kind=='PM_P' or tau==.5 and kind!='CFL1'):
     print(name,rule,tau,kind,[v and v['cfl'] for v in sel.values()],[round(row[m+'_ratio'] or 0,4)for m in methods[1:]])
assert checked==16
save('selection.csv',gates)
# Locate discrete change points exactly at eligibility boundaries.
ranges=[]
for name in refs:
 for rule in ['guarded','raw']:
  for kind in ['P','PM_G','PM_P']:
   edges=sorted({.20,.50}|{v[rule+'_tau']for v in metrics if v['reference']==name and .20<v[rule+'_tau']<.50})
   last=None
   for lo,hi in zip(edges,edges[1:]):
    sel=choose(name,rule,kind,lo)
    sig=tuple(v and v['case'] for v in sel.values())
    if last==sig:ranges[-1]['end_pct']=hi;continue
    last=sig
    ranges.append(dict(reference=name,rule=rule,criterion=kind,start_pct=lo,end_pct=hi,**pair(sel)))
save('switches.csv',ranges)
episodes=[]
for name,ref in refs.items():
 sel=choose(name,'guarded','PM_P',.5)
 for i in range(0,N,4):
  if min(abs(i-240*h)for h in hours)<=4*20:
   episodes.append(dict(reference=name,minute=i//4,hour=i/240,pressure_pa=ref[i],**{m+'_'+al+'_err_pa':cols[v['case']+al][i]-ref[i]for m,v in sel.items() for al in ('L','Q')}))
save('trajectories.csv',episodes)
print('recovered all',checked,'original NG pairwise estimates, retained',len(cases),'cases with',len(cases)*20,'timings.')

