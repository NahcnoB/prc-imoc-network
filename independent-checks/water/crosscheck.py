"""Check TNET3 reference provenance, source/host reproducibility and paired outcomes."""
import math
from run import *
verify()
for grid in [2,4]:
 for ev in fixed:
  chk=[r for r in loadcsv(data/'reference_audit.csv') if r['event']==ev]
  obs=score(ev,data/f'{ev}_2.csv')
  for ref,r in zip(chk,obs):
   assert ref['node']==r['probe']
   for a,b in [('rms_difference_m','rms_m'),('max_difference_m','peak_m'),('min_difference_m','trough_m')]:
    assert abs(float(ref[a])-r[b])<1e-10
print('Reproduced original 9,860 / 19,720-reach sensitivity, five probes per event.')
old={v['run']:v for v in loadcsv(data/'acceptance_gates.csv') if v['method']=='prc' and int(v['tolerance_pct'])=={'slow':2,'fast':5}[v['event']]}
allruns=loadcsv(out/'screen.csv')
raw=[]
for v in allruns:
 m,c,e=v['method'],int(v['cfl']),v['event']
 f=describe(e,m,c);rr=result(f)
 assert (float(v['worst_fraction'])<=1)==(v['passed']=='True')
 cfg=json.loads((f/'summary.json').read_text());assert cfg['initial_equilibrium_checked'] and cfg['initialization_mode']=='steady_t0'
 assert cfg['node_count']==129 and cfg['pipe_count']==168 and cfg['epanet_hydraulic_time_s']==0
 if m=='prc':
  prev=old[f'prc_g1_cfl{c}_{e}']
  diff=abs(float(prev['worst_gate_fraction'])-float(v['worst_fraction']))
  assert prev['passed']==v['passed']
  raw.append(dict(event=e,cfl=c,archived_worst_fraction=prev['worst_gate_fraction'],studio_worst_fraction=v['worst_fraction'],abs_difference=diff))
print('PRC historical gate fraction changes',max(v['abs_difference'] for v in raw))
assert len(raw)==14
writecsv(out/'old_vs_studio.csv',raw)
coarselimits=[r for r in allruns if (float(r['coarse_fraction'])<=1)!=(r['passed']=='True')]
print('9,860 vs 19,720 reference pass changes:',[(r['event'],r['method'],r['cfl']) for r in coarselimits])
print('Max no-event head drift [m]',max(float(v['whole_deviation_m']) for v in loadcsv(out/'hold.csv')))
print('Max junction residual [m3/s]',max(float(v['node_residual']) for v in allruns))
print('Min pressure head [m]',min(float(v['min_pressure_head_m']) for v in allruns))
if (out/'local').exists():
 host=[]
 for loc in (out/'local').glob('*/native_heads.csv'):
  study=unpack(out/'screen'/loc.parent.name/'native_heads.csv');repeat=unpack(loc)
  assert len(study[0])==len(repeat[0])
  dt=max(abs(v-u) for v,u in zip(study[0],repeat[0]))
  dh=max(abs(v-u) for col,col2 in zip(study[1:],repeat[1:]) for v,u in zip(col,col2))
  host.append(dict(key=loc.parent.name,max_dt_s=dt,max_dh_m=dh))
 if host:
  print('MacBook vs Mac Studio native heads',max(r['max_dh_m'] for r in host),len(host))
  writecsv(out/'host_checks.csv',sorted(host,key=lambda x:x['key']))

