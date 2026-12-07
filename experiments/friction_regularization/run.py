from pathlib import Path
import argparse,hashlib,json,subprocess,time
D=Path(__file__).resolve().parent;ROOT=D.parent.parent;OLD=D.parent/'friction_diagnostics'
a=argparse.ArgumentParser();a.add_argument('--grids',default='16,32,64,128,256');a.add_argument('--eps',default='0,25');a.add_argument('--invariance',action='store_true');args=a.parse_args()
base=ROOT/'results/friction_regularization';base.mkdir(parents=True,exist_ok=True)
records=[]
for eps in args.eps.split(','):
 for m in map(int,args.grids.split(',')):
  out=base/f'eps{eps}_m{m}';out.mkdir(exist_ok=True)
  exe=D/'build'/f'runner_eps{eps}'
  cmd=[str(exe),'--topology','periodic','--eos','linear','--mode','pc','--fluid','ng','--m',str(m),'--cfl','2','--friction','0.01','--initial-M','0','--initial-amplitude','1000000','--output-tau','2.1,4.3,6.5,7.7','--sample-every','0.1','--table',str(OLD/'harness/ng_eos.csv'),'--out',str(out)]
  recipe={'command':cmd,'binary_sha256':hashlib.sha256(exe.read_bytes()).hexdigest(),'table_sha256':hashlib.sha256((OLD/'harness/ng_eos.csv').read_bytes()).hexdigest()}
  if (out/'done.json').exists():
   previous=json.loads((out/'done.json').read_text());assert previous['recipe']==recipe,'stale cache';print('cached',out.name,flush=True);records.append(previous);continue
  begin=time.monotonic()
  with (out/'stdout.txt').open('w') as so,(out/'stderr.txt').open('w') as se:result=subprocess.run(cmd,stdout=so,stderr=se)
  assert result.returncode==0,(out,(out/'stderr.txt').read_text())
  source={'model':'fixed Darcy' if float(eps)==0 else 'fixed-epsilon regularized Darcy DIAGNOSTIC ONLY','S':'f*M*sqrt(M^2+epsilon^2)/(2*D*A*rho(p))','epsilon_kg_s':float(eps),'pressure_amplitude_pa':1e6,'initial_mass_flow_kg_s':0,'EOS':'affine density, matched HEOS rho and derivative at p0=5 MPa','PC_stages':2,'primary_snapshots_tau':[2.1,4.3,6.5,7.7],'dense_snapshots_tau':'0,0.1,...,8, plus primary (already on dense grid)','important':'No timing claim; elapsed includes instrumentation and output. Epsilon is fixed under refinement; solves a different diagnostic PDE when epsilon>0.'}
  (out/'actual_source.json').write_text(json.dumps(source,indent=2)+'\n')
  record={'name':out.name,'recipe':recipe,'elapsed_with_output_s':time.monotonic()-begin,'exit_code':result.returncode}
  (out/'done.json').write_text(json.dumps(record,indent=2)+'\n');records.append(record);print(record['name'],round(record['elapsed_with_output_s'],2),flush=True)
if args.invariance:
 out=base/'frozen_m16';assert not out.exists(),'refuse to overwrite invariance'
 exe=OLD/'harness/periodic_runner';cmd=list(records[0]['recipe']['command']);cmd[0]=str(exe);cmd[cmd.index('--m')+1]='16';cmd[cmd.index('--out')+1]=str(out);subprocess.run(cmd,check=True)
 (out/'invariance_recipe.json').write_text(json.dumps({'command':cmd,'binary_sha256':hashlib.sha256(exe.read_bytes()).hexdigest()},indent=2)+'\n')
(D/'execution.json').write_text(json.dumps(records,indent=2)+'\n')
