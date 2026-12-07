from pathlib import Path
import numpy as np,json,math,time
from reference import Network,L0,D
class AuditedNetwork(Network):
 def __init__(self,*args):
  super().__init__(*args);self.all_min=1e99;self.all_max=-1e99;self.all_cmax=0.;self.stages=0
 def rhs(self,y,tau):
  self.stages+=1
  for u in self.views(y):
   p,c=self.eos.properties(u[0],u[1]);self.all_min=min(self.all_min,float(min(p)));self.all_max=max(self.all_max,float(max(p)));self.all_cmax=max(self.all_cmax,float(max(c)))
  return super().rhs(y,tau)
rows=[]
for fluid in ['ng','h2']:
 for top in ['star','loop']:
  net=AuditedNetwork(fluid,top,32);y=np.zeros((2,net.nvars));p=np.linspace(3e6,8e6,10001);ratio=float(max(1/np.sqrt(net.eos.chi(p))))/net.eos.c0
  per=math.ceil(2*ratio*L0/(.4*min(net.dx)));dtau=2/per
  for i in range(4*per):y=net.step(y,i*dtau,dtau)
  before=y.copy();net.fields(y,8.);unchanged=np.array_equal(before,y)
  r={'fluid':fluid,'topology':top,'m':32,'RK_stages_checked':net.stages,'pressure_min_all_stages_Pa':net.all_min,'pressure_max_all_stages_Pa':net.all_max,'wave_speed_max_all_stages_m_s':net.all_cmax,'max_actual_CFL':net.all_cmax/net.eos.c0*L0*dtau/min(net.dx),'fields_preserves_integrated_state_exactly':unchanged}
  rows.append(r);print(r,flush=True)
(D/'stage_audit.json').write_text(json.dumps(rows,indent=2)+'\n')
