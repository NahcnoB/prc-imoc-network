from pathlib import Path
import numpy as np,json,math,csv,hashlib
from scipy.interpolate import PchipInterpolator
D=Path(__file__).resolve().parent;W=D.parent;H=W/'harness'
a=np.genfromtxt(D/'source_sampling_fields.csv',delimiter=',',names=True,dtype=None,encoding=None)
rows=[]
for fluid in ['ng','h2']:
 raw=np.loadtxt(H/f'{fluid}_eos.csv',delimiter=',',skiprows=1);rho=PchipInterpolator(raw[:,0],raw[:,1]);chi=rho.derivative()
 for m0 in sorted(set(a[a['fluid']==fluid]['initial_M'])):
  for cfl in [.5,1.,2.,4.]:
   r=a[(a['fluid']==fluid)&(a['initial_M']==m0)&(a['cfl']==cfl)]
   dt=float(r['dt_s'][0]);dx=float(r['dx_m'][0]);A=float(r['area_m2'][0]);diam=float(r['diameter_m'][0]);f=float(r['friction'][0])
   p0=r['old_p'];M0=r['old_M'];ps=r['predictor_p'];Ms=r['predictor_M'];p=r['new_p'];M=r['new_M']
   S=lambda p,M:f*M*abs(M)/(2*diam*A*rho(p))
   old=S(p0,M0);new=S(p,M);pred=S(ps,Ms)
   c=.25*(chi(p0[:-1])+chi(p0[1:])+chi(ps[:-1])+chi(ps[1:]));k=.5*A*(dt/dx+dx*c/dt);e=.5*A*(dt/dx-dx*c/dt)
   def characteristic_errors(oldsource,newsource):
    plus=(M[1:]+.5*dt*newsource[1:]+k*p[1:]-e*p[:-1])-(M0[:-1]-.5*dt*oldsource[:-1]+k*p0[:-1]-e*p0[1:])
    minus=(M[:-1]+.5*dt*newsource[:-1]-k*p[:-1]+e*p[1:])-(M0[1:]-.5*dt*oldsource[1:]-k*p0[1:]+e*p0[:-1])
    return float(max(np.max(abs(plus)),np.max(abs(minus))))
   physical=.5*A*dx*(rho(p[:-1])-rho(p0[:-1])+rho(p[1:])-rho(p0[1:]))
   discrete=.5*A*dx*c*((p[:-1]-p0[:-1])+(p[1:]-p0[1:]))
   flux=.5*dt*((M[:-1]+M0[:-1])-(M[1:]+M0[1:]))
   crossed=-.25*dt*dt*((new[1:]-new[:-1])-(old[1:]-old[:-1]))
   identity=physical-flux-crossed-(physical-discrete)
   rows.append({'fluid':fluid,'initial_M':float(m0),'nominal_CFL':cfl,'correct_old_new_source_residual_kg_s':characteristic_errors(old,new),'incorrect_predictor_in_old_source_residual_kg_s':characteristic_errors(pred,new),'incorrect_predictor_as_new_source_residual_kg_s':characteristic_errors(old,pred),'incorrect_predictor_density_for_new_source_residual_kg_s':characteristic_errors(old,f*M*abs(M)/(2*diam*A*rho(ps))),'max_source_magnitude_kg_s2':float(max(max(abs(old)),max(abs(new)))),'max_source_impulse_kg_s':float(dt*max(max(abs(old)),max(abs(new)))),'cell_storage_identity_residual_kg':float(max(abs(identity))),'pipe_crossed_source_mass_correction_kg':float(sum(crossed))})
decay=[];b=np.genfromtxt(D/'uniform_decay.csv',delimiter=',',names=True,dtype=None,encoding=None)
for fluid in ['ng','h2']:
 for sign in [-1,1]:
  prev=None
  for r in b[(b['fluid']==fluid)&(b['sign']==sign)]:
   error=abs(float(r['final_M']-r['exact_M']));q={k:(str(r[k]) if k=='fluid' else float(r[k])) for k in b.dtype.names};q['absolute_M_error_kg_s']=error
   if prev is not None:q['observed_order']=math.log2(prev/error)
   prev=error;decay.append(q)
rest=[]
for r in csv.DictReader((D/'rest.csv').open()):rest.append({k:(v if k in ['fluid','mode'] else float(v)) for k,v in r.items()})
solver=W/'solver/src/gas.cpp'
out={'scope':'Fixed Darcy f=.01, efficiency1, same unchanged PC trial solver linked; isolated analytic and algebraic tests, not the network campaign','source_sha256':hashlib.sha256(solver.read_bytes()).hexdigest(),'source_sampling':rows,'uniform_decay':decay,'rest':rest}
assert max(r['correct_old_new_source_residual_kg_s'] for r in rows)<1e-8
assert max(r['cell_storage_identity_residual_kg'] for r in rows)<1e-8
assert max(r['max_pressure_drift_Pa'] for r in rest)<1e-6
assert max(r['max_abs_M'] for r in rest)<1e-8
assert all(1.98<r['observed_order']<2.02 for r in decay if r['steps']==64)
(D/'source_sampling_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print('correct characteristic residual',max(r['correct_old_new_source_residual_kg_s'] for r in rows))
print('cell storage identity residual',max(r['cell_storage_identity_residual_kg'] for r in rows))
print('rest',rest)
for r in decay:
 if r['steps']==64:print('finest_decay',r)
