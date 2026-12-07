#!/usr/bin/env python3
"""Reconstruct Trollheim's measured hydraulic experiment, without parameter fitting.

Original crossed-trapezoidal PRC spatial equations, pipe Schur complements,
a fully coupled surge-shaft ODE and the paper's simple hydraulic turbine law.
This research driver does not validate a runner map or generator/rotor dynamics.
Input: author-supplied Trollheim_data.xlsx (3600 one-second averaged records).
Dependencies: numpy, scipy. Data extraction uses only the Python stdlib.
"""
from __future__ import annotations
import argparse, hashlib, json, math, time, zipfile
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from scipy.linalg import cholesky_banded, cho_solve_banded
from scipy.optimize import brentq

G=9.80665; RHO=997.; MU=.89e-3; PATM=101300.; ROUGH=5e-5
A_DEFAULT=math.sqrt(1/(RHO*4.5e-10)); CV=6.5
Z=np.array([372.,363.,365.,356.,123.,123.,18.,17.5,14.,22.6])
GEOMETRY=[('I1',0,1,81.5,6.3),('I2',1,2,395.,6.3),
          ('I3',2,3,4020.,6.3),('P1',3,4,363.,4.7),
          ('P2',5,6,145.,3.3),('D1',7,8,601.,6.3),('D2',8,9,21.,6.3)]
SURGE_A=math.pi*3.4**2/4; SURGE_COS=75.5/87
AUTHOR_SHA='036b4f8aef071cedf467d4dc230c6bda7bd1a856'
CODE_SHA='55e8213f25df9777c42f8bcbc25a5a7b7bdb9c60'

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load_xlsx(path):
    ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    with zipfile.ZipFile(path) as z:
        root=ET.fromstring(z.read('xl/worksheets/sheet2.xml'))
    rows=[]
    for row in root.findall('x:sheetData/x:row',ns):
        cells=row.findall('x:c',ns)
        if len(cells)==7 and all(c.get('t')!='s' for c in cells):
            rows.append([float(c.find('x:v',ns).text) for c in cells])
    data=np.asarray(rows)
    if data.shape!=(3600,7): raise ValueError(f'Expected3600x7 author records; got {data.shape}')
    return data

class Friction:
    """Author Swamee-Jain law, corrected SI roughness, original2100-2300 blend."""
    def __init__(self,D):
        self.D=np.asarray(D,dtype=float); self.A=math.pi*self.D**2/4
        self.re_factor=RHO*self.D/(MU*self.A)
        self.c=1/(2*self.D*self.A)
        self.flo=64/2100.; self.dlo=-64/2100.**2
        arg=ROUGH/(3.7*self.D)+5.74/2300.**.9
        self.fhi=1/(2*np.log10(arg))**2
        self.dhi=-.25*.316/2300.**1.25
    def source(self,q):
        q=np.asarray(q); aq=np.abs(q); re=aq*self.re_factor
        safe=np.maximum(re,1.); arg=ROUGH/(3.7*self.D)+5.74/(safe+1e-3)**.9
        lg=np.log10(arg); f=.25/lg**2
        df=(-.5/lg**3)*(1/(arg*np.log(10)))*(-.9*5.74/(safe+1e-3)**1.9)
        t=np.clip((re-2100)/200,0,1)
        fb=(2*t**3-3*t**2+1)*self.flo+(t**3-2*t**2+t)*200*self.dlo+(-2*t**3+3*t**2)*self.fhi+(t**3-t**2)*200*self.dhi
        db=((6*t*t-6*t)*self.flo+(3*t*t-4*t+1)*200*self.dlo+(-6*t*t+6*t)*self.fhi+(3*t*t-2*t)*200*self.dhi)/200
        f=np.where(re<2300,fb,f); df=np.where(re<2300,db,df)
        s=self.c*f*q*aq; ds=self.c*(2*f*aq+df*self.re_factor*aq*aq)
        lam=64*self.c/self.re_factor
        return np.where(re<=2100,lam*q,s),np.where(re<=2100,lam,ds)
    def inverse(self,b,halfdt):
        # Monotone implicit local source; current f(Re) is differentiated.
        q=np.asarray(b).copy()
        for _ in range(15):
            s,ds=self.source(q); delta=(q+halfdt*s-b)/(1+halfdt*ds);q-=delta
            if np.max(np.abs(delta))<2e-13:break
        else:raise RuntimeError('Port source inverse failed')
        _,ds=self.source(q)
        return q,1/(1+halfdt*ds)

FIT_FRICTIONS={4.7:Friction(4.7),3.3:Friction(3.3)}; SURGE_FRICTION=Friction(3.4)
def fitting(q):
    """Published library pressure-drop convention for a square fitting.
    Correct area pi*D^2/4 and flow-aware contraction/expansion, including the
    short reverse-flow events after guide closure. No fitted minor-loss term.
    """
    reverse=q<0;D1,D2=(3.3,4.7) if reverse else (4.7,3.3)
    fr=FIT_FRICTIONS[D1];aq=abs(q);re=aq*float(fr.re_factor);d=D1/D2;area=math.pi*D1**2/4
    if not reverse and re<2500:
        coef=(d**4-1)/(2*G*area**2)
        return coef*(1.2*q*q+160*q/float(fr.re_factor)),coef*(2.4*q+160/float(fr.re_factor))
    if reverse and re<4000:
        phi=2*(1-d**4);dphi=0.
    else:
        s,ds=fr.source(aq)
        f=float(s)/(float(fr.c)*aq*aq)
        df=(float(ds)/float(fr.c)-2*f*aq)/(aq*aq)
        if reverse:phi=(1+.8*f)*(1-d*d)**2;dphi=.8*df*(1-d*d)**2
        else:phi=(.6+.48*f)*d*d*(d*d-1);dphi=.48*df*d*d*(d*d-1)
    sign=-1 if reverse else 1
    return sign*phi*aq*aq/(2*G*area**2),(2*phi*aq+dphi*aq*aq)/(2*G*area**2)

def surge_accel(H,h,q):
    ell=h/SURGE_COS
    s,ds=SURGE_FRICTION.source(q)
    acc=G*SURGE_A/ell*(H-356-h)-float(s)
    return acc,G*SURGE_A/ell,-G*SURGE_A*SURGE_COS*(H-356)/(h*h),-float(ds)

class Pipe:
    def __init__(self,geo,dx,a,dt,H,q):
        self.name,self.u,self.v,self.L,self.D=geo
        self.N=max(1,int(math.ceil(self.L/dx)));self.dx=self.L/self.N
        self.a=a;self.A=math.pi*self.D**2/4;self.fr=Friction(self.D)
        alpha=a*dt/self.dx;Y=G*self.A/a
        self.alpha=alpha;self.k=Y*(alpha*alpha+1)/(2*alpha);self.l=Y*(alpha*alpha-1)/(2*alpha)
        self.H=np.linspace(H[self.u],H[self.v],self.N+1);self.Q=np.full(self.N+1,q)
        k,l=self.k,self.l;n=self.N-1
        if n:
            band=np.zeros((2,n));band[0]=2*k;band[1,:-1]=-l
            self.factor=cholesky_banded(band,lower=True,check_finite=False)
            E=np.zeros((n,2));E[0,0]=-l;E[-1,1]=-l;self.E=E
            self.TinvE=cho_solve_banded((self.factor,True),E,check_finite=False)
            self.K=np.diag([k,k])-E.T@self.TinvE
        else:self.K=np.array([[k,-l],[-l,k]])
    def prepare(self,dt):
        H,Q,k,l=self.H,self.Q,self.k,self.l; S,_=self.fr.source(Q);self.oldS=S
        R=np.array([-k*H[1]+l*H[0]+Q[1]-.5*dt*S[1],
                    -k*H[-2]+l*H[-1]-Q[-2]+.5*dt*S[-2]])
        if self.N>1:
            b=k*(H[:-2]+H[2:])-2*l*H[1:-1]+Q[:-2]-Q[2:]-.5*dt*(S[:-2]-S[2:])
            self.Tinvb=cho_solve_banded((self.factor,True),b,check_finite=False)
            R+=self.E.T@self.Tinvb
        self.c=R
    def update(self,Hnodes,ports,dt):
        oldH,oldQ,S=self.H,self.Q,self.oldS
        H=np.empty_like(oldH); H[[0,-1]]=Hnodes[[self.u,self.v]]
        if self.N>1:H[1:-1]=self.Tinvb-self.TinvE@H[[0,-1]]
        Q=np.empty_like(oldQ);Q[0]=ports[0];Q[-1]=-ports[1]
        if self.N>1:
            b=.5*(oldQ[:-2]+oldQ[2:]+self.k*(oldH[:-2]-oldH[2:])+self.l*(H[:-2]-H[2:])-.5*dt*(S[:-2]+S[2:]))
            Q[1:-1],_=self.fr.inverse(b,.5*dt)
        self.H,self.Q=H,Q
        Sn,_=self.fr.source(Q)
        dV=G*self.A*self.dx/self.a**2*(np.sum(H-oldH)-.5*(H[0]-oldH[0]+H[-1]-oldH[-1]))
        flux=.5*dt*((oldQ[0]+Q[0])-(oldQ[-1]+Q[-1]))
        corr=dt*dt/4*((Sn[-1]-Sn[0])-(S[-1]-S[0]))
        # All actual discrete characteristic residuals, not only Newton rows.
        rp=Q[1:]+self.k*H[1:]-self.l*H[:-1]-(oldQ[:-1]+self.k*oldH[:-1]-self.l*oldH[1:]-.5*dt*(S[:-1]+Sn[1:]))
        rm=Q[:-1]-self.k*H[:-1]+self.l*H[1:]-(oldQ[1:]-self.k*oldH[1:]+self.l*oldH[:-1]-.5*dt*(S[1:]+Sn[:-1]))
        return dV,flux,corr,max(float(np.max(np.abs(rp))),float(np.max(np.abs(rm))))

class Network:
    def __init__(self,data,dt,dx,a,hold=False):
        self.data=data;self.dt=dt;self.dx=dx;self.a=a;self.hold=hold;self.t=0.
        u,tail=self.boundary(0.)
        def evaluate(q):
            H=np.zeros(10);H[0]=418.5
            for geo in GEOMETRY[:4]:
                name,i,j,L,D=geo;S,_=Friction(D).source(q);H[j]=H[i]-float(S)*L/(G*(math.pi*D*D/4))
            H[5]=H[4]-fitting(q)[0]
            _,i,j,L,D=GEOMETRY[4];S,_=Friction(D).source(q);H[j]=H[i]-float(S)*L/(G*(math.pi*D*D/4))
            H[9]=tail
            for geo in GEOMETRY[:4:-1]:
                _,i,j,L,D=geo;S,_=Friction(D).source(q);H[i]=H[j]+float(S)*L/(G*(math.pi*D*D/4))
            dH=H[6]-H[7]-(Z[6]-Z[7]);target=CV*u*math.sqrt(max(0,RHO*G*dH/PATM))
            return q-target,H
        q=brentq(lambda q:evaluate(q)[0],0,80,xtol=1e-14)
        _,H=evaluate(q); self.H=H;self.hs=H[3]-356;self.qs=0.;self.qfit=q;self.qt=q
        self.pipes=[Pipe(geo,dx,a,dt,H,q) for geo in GEOMETRY]
        self.initial={'H':H.tolist(),'flow_m3_s':q,'surge_height_m':self.hs,'gate':u,'tail_m':tail,'closure_residual':evaluate(q)[0]}
        self.port_nodes=np.array([[p.u,p.v] for p in self.pipes]).ravel()
        self.port_fr=Friction(np.repeat([p.D for p in self.pipes],2))
        self.K=np.zeros((14,10))
        for e,p in enumerate(self.pipes):self.K[2*e:2*e+2,[p.u,p.v]]=p.K
        self.last_ports=np.array([[q,-q] for p in self.pipes]).ravel()
        self.max_char=0.;self.max_node=0.;self.max_modvol=0.;self.cumulative_physical=0.;self.cumulative_modified=0.;self.total_abs_flux=0.
        self.max_iteration=0;self.min_hs=self.hs;self.max_hs=self.hs
    def boundary(self,t):
        t=0. if self.hold else min(t,3599.)
        # Measured servo metadata says mm; the published model divides its values by100.
        i=int(t);w=t-i;j=min(i+1,3599)
        v=(1-w)*self.data[i]+w*self.data[j]
        return float(np.clip(v[2],.001,100)/100),float(v[4])
    def solve_step(self):
        dt=self.dt;u,tail=self.boundary(self.t+dt)
        for p in self.pipes:p.prepare(dt)
        c=np.concatenate([p.c for p in self.pipes]);oldH=self.H.copy();oldh=self.hs;oldq=self.qs
        aold=surge_accel(oldH[3],oldh,oldq)[0]
        x=np.r_[oldH[1:9],self.qfit,self.qt,oldh,oldq]
        def evaluate(x):
            H=np.r_[418.5,x[:8],tail];qf,qt,h,qs=x[8:]
            ports,inv=self.port_fr.inverse(self.K@H+c,.5*dt)
            balance=np.bincount(self.port_nodes,weights=ports,minlength=10)
            balance[4]+=qf;balance[5]-=qf;balance[6]+=qt;balance[7]-=qt;balance[3]+=qs
            nodeJ=np.zeros((10,10));np.add.at(nodeJ,self.port_nodes,inv[:,None]*self.K)
            res=np.zeros(12);J=np.zeros((12,12));res[:8]=balance[1:9];J[:8,:8]=nodeJ[1:9,1:9]
            J[3,8]=1;J[4,8]=-1;J[5,9]=1;J[6,9]=-1;J[2,11]=1
            drop,ddrop=fitting(qf);res[8]=H[4]-H[5]-drop;J[8,3]=1;J[8,4]=-1;J[8,8]=-ddrop
            dhead=H[6]-H[7]-(Z[6]-Z[7])
            if dhead<=0 or h<=0:raise ValueError('Nonphysical trial state')
            target=CV*u*math.sqrt(RHO*G*dhead/PATM);grad=target/(2*dhead)
            res[9]=qt-target;J[9,9]=1;J[9,5]=-grad;J[9,6]=grad
            res[10]=h-oldh-.5*dt*SURGE_COS/SURGE_A*(oldq+qs);J[10,10]=1;J[10,11]=-.5*dt*SURGE_COS/SURGE_A
            acc,dH,dh,dq=surge_accel(H[3],h,qs)
            res[11]=qs-oldq-.5*dt*(aold+acc);J[11,11]=1-.5*dt*dq;J[11,10]=-.5*dt*dh;J[11,2]=-.5*dt*dH
            return res,J,ports,H
        for it in range(20):
            res,J,ports,H=evaluate(x);norm=np.max(np.abs(res))
            if norm<1e-9:break
            delta=np.linalg.solve(J,-res);w=1.
            while w>=1/1024:
                try:rr,*_=evaluate(x+w*delta);nn=np.max(np.abs(rr))
                except ValueError:nn=math.inf
                if nn<norm or nn<1e-9:break
                w*=.5
            else:raise RuntimeError(f'Newton failed t={self.t}: residual {norm}')
            x+=w*delta
        else:raise RuntimeError(f'Newton limit at {self.t}')
        oldext=self.pipes[0].Q[0]-self.pipes[-1].Q[-1]
        V=0.;corr=0.;maxchar=0.
        for i,p in enumerate(self.pipes):
            dV,flux,cc,char=p.update(H,ports[2*i:2*i+2],dt);V+=dV;corr+=cc;maxchar=max(maxchar,char)
        V+=SURGE_A/SURGE_COS*(x[10]-oldh)
        newext=self.pipes[0].Q[0]-self.pipes[-1].Q[-1];external=.5*dt*(oldext+newext)
        physical=V-external;modified=physical+corr
        self.cumulative_physical+=physical;self.cumulative_modified+=modified
        self.total_abs_flux+=.5*dt*(abs(self.pipes[0].Q[0])+abs(self.pipes[-1].Q[-1]))
        self.max_modvol=max(self.max_modvol,abs(modified));self.max_char=max(self.max_char,maxchar);self.max_node=max(self.max_node,float(np.max(np.abs(res[:8]))));self.max_iteration=max(self.max_iteration,it)
        self.H=H;self.qfit,self.qt,self.hs,self.qs=x[8:];self.last_ports=ports;self.t+=dt
        self.min_hs=min(self.min_hs,self.hs);self.max_hs=max(self.max_hs,self.hs)
    def sample(self):
        pin=PATM+RHO*G*(self.H[6]-Z[6]);pout=PATM+RHO*G*(self.H[7]-Z[7]);gate,tail=self.boundary(self.t)
        return [self.t,pin/1000,pout/1000,self.qt,self.hs,self.qs,gate,tail,self.H[3],self.pipes[0].Q[0],self.pipes[-1].Q[-1]]

def topology(dx,a):
    return {'provenance':{'doi':'10.3390/en12122303','author_data_sha':AUTHOR_SHA,'OpenHPL_v1_sha':CODE_SHA},
      'scope':'Trollheim hydraulic waterway; simple turbine Cv law, no rotor dynamics, no fitted coefficients',
      'nodes':[{'id':i,'elevation_m':float(z),'kind':('reservoir' if i in (0,9) else 'surge_junction' if i==3 else 'junction')} for i,z in enumerate(Z)],
      'pipes':[{'id':name,'from':i,'to':j,'length_m':L,'diameter_m':D,'wave_speed_m_s':a,'reaches':max(1,int(math.ceil(L/dx)))} for name,i,j,L,D in GEOMETRY],
      'devices':[{'id':'contraction','from':4,'to':5,'diameters_m':[4.7,3.3],'model':'published OpenHPL square-contraction pressure loss with correct SI area'}, {'id':'turbine','from':6,'to':7,'Cv_m3_s':CV,'model':'Q=Cv*u*sqrt(delta_p/p_atm); measured servo /100, no rotating dynamics'}],
      'storage':[{'node':3,'type':'open_surge_shaft','diameter_m':3.4,'length_m':87.,'vertical_height_m':75.5,'base_elevation_m':356.}],
      'boundaries':[{'node':0,'type':'fixed_head','head_m':418.5},{'node':9,'type':'measured_head','input':'p_surna_a_ Mean (m asl)'}],
      'constants':{'rho_kg_m3':RHO,'g_m_s2':G,'mu_pa_s':MU,'atmospheric_pressure_pa':PATM,'roughness_m':ROUGH},
      'observations':[{'node':6,'quantity':'pressure','raw_column':'p_penstock_a_ Mean ','unit':'kPa'},{'node':7,'quantity':'pressure','raw_column':'p_dt_b_ Mean ','unit':'kPa'},{'device':'turbine','quantity':'volume_flow','raw_column':'Q_tunnel_ Mean ','unit':'m3/s','source_description':'Flow Turbine - measured this ATT system.'}],
      'forcing':[{'device':'turbine','quantity':'guide input','raw_column':'pos_servo_ Mean ','conversion':'clip to[0.001,100],divide100 as author model; source sheet labels mm'},{'node':9,'quantity':'tailwater level','raw_column':'p_surna_a_ Mean ','unit':'m above sea level'}],
      'counts':{'nodes':10,'pipes':7,'turbines':1,'fittings':1,'dynamic_storage':1,'fixed_head_boundaries':2}}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--xlsx',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--dt',type=float,default=1.);p.add_argument('--dx',type=float,default=100.);p.add_argument('--wave-speed',type=float,default=A_DEFAULT);p.add_argument('--duration',type=float,default=3599.);p.add_argument('--hold',action='store_true');p.add_argument('--roughness',type=float,default=5e-5,help='SI m; baseline paper0.05mm, archival unit audit0.05m')
    args=p.parse_args();
    global ROUGH,FIT_FRICTIONS,SURGE_FRICTION
    ROUGH=args.roughness;FIT_FRICTIONS={4.7:Friction(4.7),3.3:Friction(3.3)};SURGE_FRICTION=Friction(3.4)
    args.output.mkdir(parents=True,exist_ok=True)
    if args.dt<=0 or args.dx<=0 or args.wave_speed<=0:raise ValueError('Positive numerical inputs required')
    nsteps=int(round(args.duration/args.dt))
    if abs(nsteps*args.dt-args.duration)>1e-7:raise ValueError('Duration must be exact timestep multiple')
    data=load_xlsx(args.xlsx);net=Network(data,args.dt,args.dx,args.wave_speed,args.hold)
    rows=[net.sample()];start=time.perf_counter()
    for k in range(nsteps):
        net.solve_step();rows.append(net.sample())
        if (k+1)%1000==0:print(f't={net.t:g}s NewtonMax={net.max_iteration}',flush=True)
    elapsed=time.perf_counter()-start;rows=np.array(rows)
    np.savetxt(args.output/'history.csv',rows,delimiter=',',header='time_s,pin_kpa,pout_kpa,turbine_flow_m3_s,surge_height_m,surge_flow_m3_s,guide_fraction,tail_level_m,surge_junction_head_m,intake_flow_m3_s,tail_flow_m3_s',comments='')
    selected=np.abs(rows[:,0]-np.round(rows[:,0]))<1e-7;pred=rows[selected];indices=np.round(pred[:,0]).astype(int)
    mask=indices<3600;pred=pred[mask];indices=indices[mask];obs=data[indices]
    metrics={}
    for name,ci,di in [('pin_kpa',1,3),('pout_kpa',2,0),('flow_m3_s',3,6)]:
        e=pred[:,ci]-obs[:,di]
        metrics[name]={'count':len(e),'rmse':float(np.sqrt(np.mean(e*e))),'bias':float(np.mean(e)),'mae':float(np.mean(np.abs(e))),'max_abs':float(np.max(np.abs(e))),'observed_range':[float(obs[:,di].min()),float(obs[:,di].max())], 'range_nrmse_percent':float(100*np.sqrt(np.mean(e*e))/np.ptp(obs[:,di])),'first_sample_difference':float(e[0])}
    info={'status':'completed','model_scope':'hydraulic-system validation with simple fixed-Cv turbine boundary; not turbine-runner or rotor validation','method':'original crossed-trapezoidal PRC-iMOC spatial equations, pipe-interior Schur complement, coupled trapezoidal dynamic surge shaft','roughness_m':ROUGH,'dt_s':args.dt,'dx_max_m':args.dx,'wave_speed_m_s':args.wave_speed,'duration_s':args.duration,'hold':args.hold,'data_sha256':sha(args.xlsx),'script_sha256':sha(__file__),'initial':net.initial,'metrics_common_integer_times':metrics,'sampling_note':'author observations are1s averages; elapsed zero assigned to first record, no data-fitted time shift; metrics above use integer-time model samples','cfl_range':[min(p.alpha for p in net.pipes),max(p.alpha for p in net.pipes)],'reaches':[p.N for p in net.pipes],'newton_max_iterations':net.max_iteration,'max_nodal_residual_m3_s':net.max_node,'max_characteristic_residual_m3_s':net.max_char,'max_step_modified_storage_residual_m3':net.max_modvol,'cumulative_physical_storage_residual_m3':net.cumulative_physical,'cumulative_modified_storage_residual_m3':net.cumulative_modified,'total_abs_boundary_throughput_m3':net.total_abs_flux,'surge_height_range_m':[net.min_hs,net.max_hs],'wall_seconds_diagnostic_only':elapsed,'numpy_version':np.__version__}
    if args.hold:info['hold_max_pressure_change_kpa']=float(np.max(np.abs(rows[:,1:3]-rows[0,1:3])))
    (args.output/'summary.json').write_text(json.dumps(info,indent=2)+'\n');(args.output/'topology.json').write_text(json.dumps(topology(args.dx,args.wave_speed),indent=2)+'\n')
    print(json.dumps(info,indent=2),flush=True)
if __name__=='__main__':main()
