import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pathlib import Path
import numpy as np,json,csv,math,hashlib
from scipy.interpolate import PchipInterpolator
D=Path(__file__).resolve().parent;W=D.parent;OLD=__import__('sourcefree_location').sourcefree_root();TAU=[2.,4.,6.,8.];cache={}
def ready(path):
 try:return json.loads((path/'run.json').read_text())
 except (FileNotFoundError,json.JSONDecodeError):return None
def load(path):
 if path in cache:return cache[path]
 a=np.genfromtxt(path/'fields.csv',names=True,delimiter=',',dtype=None,encoding=None);geom=list(csv.DictReader((path/'pipes.csv').open()));fields={}
 for t in TAU:
  fields[t]=[]
  for g in geom:
   z=a[(np.isclose(a['tau'],t))&(a['pipe']==g['pipe'])]
   assert len(z)==int(g['reaches'])+1
   fields[t].append({'x':z['x_m'],'p':z['p_pa'],'M':z['m_kg_s']})
 cache[path]=(fields,geom);return fields,geom
def zero_distance(x,M,point):
 ids=np.flatnonzero(M[:-1]*M[1:]<0);zeros=list(x[M==0])
 zeros.extend(x[i]-M[i]*(x[i+1]-x[i])/(M[i+1]-M[i]) for i in ids)
 return float(min(abs(z-point) for z in zeros)) if zeros else None
def norm(a,b,geom):
 per=[];locations=[];L=sum(float(g['length_m']) for g in geom)
 for t in TAU:
  squares={'p':0.,'M':0.};largest={'p':0.,'M':0.};ends={'p':0.,'M':0.};loc={}
  for e,(aa,bb,g) in enumerate(zip(a[t],b[t],geom)):
   ratio=(len(bb['x'])-1)//(len(aa['x'])-1);assert ratio>=1 and len(bb['x'])-1==ratio*(len(aa['x'])-1)
   assert np.max(abs(aa['x']-bb['x'][::ratio]))<1e-9
   weights=np.full(len(aa['x']),float(g['dx_m']));weights[[0,-1]]*=.5
   for var in ['p','M']:
    err=aa[var]-bb[var][::ratio];squares[var]+=float(weights@(err*err));j=int(np.argmax(abs(err)))
    if abs(err[j])>largest[var]:
     largest[var]=float(abs(err[j]));point=float(aa['x'][j]);mf=float(bb['M'][::ratio][j]);mx=float(max(abs(bb['M'])))
     loc[var]={'variable':var,'tau':t,'pipe':g['pipe'],'index':j,'x_m':point,'pipe_length_m':float(g['length_m']),'at_endpoint':j==0 or j==len(err)-1,'signed_difference':float(err[j]),'fine_pressure_Pa':float(bb['p'][::ratio][j]),'fine_M_kg_s':mf,'abs_M_over_pipe_max':abs(mf)/mx if mx else None,'distance_to_nearest_fine_flow_zero_m':zero_distance(bb['x'],bb['M'],point)}
    for j,node in [(0,g['start']),(-1,g['end'])]:
     if node.startswith('J'):ends[var]=max(ends[var],float(abs(err[j])))
  per.append({'tau':t,**{v+'_rms':math.sqrt(squares[v]/L) for v in squares},**{v+'_max':largest[v] for v in largest},**{v+'_junction_max':ends[v] for v in ends}})
  locations.extend(loc.values())
 pooled={k:math.sqrt(sum(r[k]**2 for r in per)/len(per)) if k.endswith('_rms') else max(r[k] for r in per) for k in per[0] if k!='tau'}
 maximum_locations={v:max([r for r in locations if r['variable']==v],key=lambda r:abs(r['signed_difference'])) for v in ['p','M']}
 return {'pooled':pooled,'per_time':per,'max_difference_locations':maximum_locations,'locations_per_time':locations}
rows=[];completed=[]
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  for cfl in [.5,1.,2.,4.]:
   previous=None
   for m in [1,2,4,8,16,32,64,128,256]:
    path=W/'runs'/f'{fluid}_{top}_pc_m{m}_cfl{cfl:g}';fine=W/'runs'/f'{fluid}_{top}_pc_m{m*2}_cfl{cfl:g}'
    meta=ready(path);meta2=ready(fine)
    if not meta or not meta2:continue
    assert meta['darcy_friction']==meta2['darcy_friction']==.01
    a,g=load(path);b,_=load(fine);r={'fluid':fluid,'topology':top,'nominal_CFL':cfl,'m_coarse':m,'m_fine':2*m,**norm(a,b,g)}
    if previous:
     assert m==previous['m_coarse']*2
     r['order']={k:math.log2(previous['pooled'][k]/r['pooled'][k]) for k in r['pooled']}
    rows.append(r);previous=r
   if previous:print(fluid,top,cfl,previous['m_coarse'],{k:round(v,4) for k,v in previous.get('order',{}).items()},flush=True)
# Compare to parent current metrics, where same differences already exist; root may update independently.
parent=json.loads((W/'metrics_self.json').read_text()) if (W/'metrics_self.json').exists() else []
relative=0;matches=0
for r in rows:
 hits=[a for a in parent if (a['fluid'],a['topology'],a['mode'],a['cfl'],a['m'])==(r['fluid'],r['topology'],'pc',r['nominal_CFL'],r['m_coarse'])]
 if hits:
  matches+=1
  for k in r['pooled']:relative=max(relative,abs(r['pooled'][k]-hits[0]['pooled'][k])/max(abs(r['pooled'][k]),1e-100))
activity=[]
for fluid in ['ng','h2']:
 raw=np.loadtxt(W/'harness'/f'{fluid}_eos.csv',delimiter=',',skiprows=1);rho=PchipInterpolator(raw[:,0],raw[:,1])
 for top in ['star','loop']:
  current=W/'runs'/f'{fluid}_{top}_pc_m32_cfl1';free=OLD/'runs'/f'{fluid}_{top}_pc_m32_cfl1'
  if not ready(current) or not ready(free):continue
  a,g=load(current);b,_=load(free);diff=norm(a,b,g)
  meta=ready(current);fm=ready(free)
  for key in ['nominal_dt_s','duration_s','c0_m_s','p0_pa','amplitude_pa']:assert meta[key]==fm[key]
  per=[]
  for t in TAU:
   ss={'friction':{'p':0.,'M':0.},'free':{'p':0.,'M':0.}};L=0;maxsource=0
   for aa,bb,gg in zip(a[t],b[t],g):
    dx=float(gg['dx_m']);weights=np.full(len(aa['x']),dx);weights[[0,-1]]*=.5;L+=float(gg['length_m']);diam=float(gg['diameter_m']);A=math.pi*diam**2/4
    source=.01*aa['M']*abs(aa['M'])/(2*diam*A*rho(aa['p']));maxsource=max(maxsource,float(max(abs(source))))
    for name,state in [('friction',aa),('free',bb)]:
     ss[name]['p']+=float(weights@((state['p']-5e6)**2));ss[name]['M']+=float(weights@(state['M']**2))
   p={name:{v:math.sqrt(ss[name][v]/L) for v in ['p','M']} for name in ss}
   per.append({'tau':t,'pressure_perturbation_RMS_friction_Pa':p['friction']['p'],'pressure_perturbation_RMS_free_Pa':p['free']['p'],'pressure_RMS_ratio':p['friction']['p']/p['free']['p'],'M_RMS_friction_kg_s':p['friction']['M'],'M_RMS_free_kg_s':p['free']['M'],'M_RMS_ratio':p['friction']['M']/p['free']['M'],'max_Darcy_source_kg_s2':maxsource})
  activity.append({'fluid':fluid,'topology':top,'m':32,'nominal_CFL':1,'same_grid_time_IC_BC':True,'friction_minus_free':diff,'signal_and_source_per_time':per})
latest=[]
for f in ['ng','h2']:
 for t in ['star','loop']:
  for c in [.5,1.,2.,4.]:
   rr=[r for r in rows if (r['fluid'],r['topology'],r['nominal_CFL'])==(f,t,c)]
   if rr:latest.append(rr[-1])
output={'scope':'Read-only direct nodal self-refinement audit at tau2/4/6/8; sources fixed Darcy .01','parent_matching_rows':matches,'max_relative_difference_from_parent_norm':relative,'rows':rows,'last_completed_pairs':latest,'friction_activity':activity}
(D/'network_self_audit.json').write_text(json.dumps(output,indent=2)+'\n')
flat=[]
for r in latest:
 flat.append({k:r[k] for k in ['fluid','topology','nominal_CFL','m_coarse','m_fine']}|r['pooled']|{'order_'+k:v for k,v in r.get('order',{}).items()})
with (D/'network_self_last_pairs.csv').open('w') as f:
 wr=csv.DictWriter(f,fieldnames=list(flat[0]));wr.writeheader();wr.writerows(flat)
print('matching parent rows',matches,'relative discrepancy',relative)
for r in activity:
 print('activity',r['fluid'],r['topology'],[(x['tau'],round(x['pressure_RMS_ratio'],3),round(x['M_RMS_ratio'],3),round(x['max_Darcy_source_kg_s2'],3)) for x in r['signal_and_source_per_time']])
