"""Independent residual and grid-aligned checks for the TNET3 comparison.
Run python3 control_water.py from the solver folder after building the driver.
No additional Python packages. Temporary run folders are removed automatically.
"""
from pathlib import Path
import sys, math, os, subprocess, tempfile, csv
solver = Path(__file__).resolve().parent
inputs = solver.parent / 'inputs'
lib = Path(os.environ.get('V50_EPANET_LIBRARY', solver.parent/'deps/libepanet2.dylib')).resolve()
base=0.011461894363375785

def load(f):
    with f.open(newline='') as fi:
        return list(csv.DictReader(fi))

def run(out, grid, dt, n, method, ramp):
    subprocess.run([str(solver/'water'),str(inputs/'TNET3.inp'),str(out),str(lib),
                    str(inputs/grid),method,str(dt),str(dt*n),str(dt),str(ramp),'1','0','steady_t0'],
                   check=True,stdout=subprocess.DEVNULL,env={**os.environ,'WATER_DUMP':'1'})
    return out

def columns(folder,name):
    with (folder/name).open(newline='') as fi:
        reader=csv.reader(fi)
        next(reader)
        return [list(map(float,r)) for r in reader]

def check_aligned(d):
    dt=base/3
    dirs={m:run(d/m,'grid_aligned2.csv',dt,500,m,.5) for m in ['prc','comp','moc']}
    for m in ['prc','moc']:
        for f in ['native_heads.csv','final_state.csv']:
            a,b=[columns(dirs[k],f) for k in ['comp',m]]
            assert len(a)==len(b)
            errs=[max(abs(i-j) for i,j in zip(col1,col2)) for col1,col2 in zip(zip(*a),zip(*b))]
            if f=='native_heads.csv':
                print('CFL 1, comp vs '+m+', max probe head difference [m]',max(errs[1:]))
                assert max(errs[1:])<1e-6
            else:
                print('CFL 1, comp vs '+m+', max final all-point H,Q differences [m,m^3/s]',errs[2],max(errs[3:]))
                assert errs[2]<1e-6 and max(errs[3:])<1e-9

def check_char(d,cfl,n,ramp):
    dt=base*cfl
    for m in ['prc','comp']:
        ds=[run(d/(m+str(cfl)+'_'+str(j)),'grid1.csv',dt,j,m,ramp) for j in [n-1,n]]
        x,y=[columns(f,'final_state.csv') for f in ds]
        pipes=load(ds[0]/'initial/epanet_initial_pipes.csv')
        grid={r['pipe_id']:int(r['reaches']) for r in load(inputs/'grid1.csv')}
        count=0
        err=0
        dt0=n*dt-(n-1)*dt
        for i in range(len(x)-1):
            L=x[i];R=x[i+1]
            if L[0]!=R[0]: continue
            assert R[1]==L[1]+1 and L[3]==L[4] and R[3]==R[4]
            p=pipes[int(L[0])]
            a,D,f,ell=[float(p[k]) for k in ['wave_speed_m_s','diameter_m','initial_effective_darcy_f','length_m']]
            A=math.pi*D**2/4;Y=9.807*A/a
            c=a*dt0/(ell/grid[p['epanet_id']])
            H,J=L[2],R[2];V,W=y[i][2],y[i+1][2]
            q,r=L[3],R[3];u,v=y[i][3],y[i+1][3]
            S=lambda z:f*z*abs(z)/(2*D*A)
            if m=='comp':
                # Scale the compensated equations by C^2 before evaluation.
                k=.5*(c*c+1);l=.5*(c*c-1)
                cp=(k*(v-q)-l*(u-r)+Y*c*(W-H)+.5*dt0*(S(q)+S(v)))/(c*c)
                cm=(k*(u-r)-l*(v-q)-Y*c*(V-J)+.5*dt0*(S(r)+S(u)))/(c*c)
            else:
                k=.5*Y*(c+1/c);l=.5*Y*(c-1/c)
                cp=(v-q)+k*(W-H)-l*(V-J)+.5*dt0*(S(q)+S(v))
                cm=(u-r)-k*(V-J)+l*(W-H)+.5*dt0*(S(r)+S(u))
            err=max(err,abs(cp),abs(cm))
            count+=2
        print('Nominal max CFL',cfl,m,'number of characteristics',count,'max residual [m^3/s]',err)
        assert count==5014 and err<1e-9

with tempfile.TemporaryDirectory() as td:
    d=Path(td)
    check_aligned(d)
    check_char(d,2,55,.5)
    check_char(d,16,19,5.)
