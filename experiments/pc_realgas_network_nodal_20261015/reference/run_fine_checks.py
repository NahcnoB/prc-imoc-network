from pathlib import Path
import subprocess,sys,json,os,concurrent.futures
D=Path(__file__).resolve().parent
cases=[(f,t,m,c) for f in ['ng','h2'] for t in ['star','loop'] for m,c in [(128,.4),(64,.2)]]
def one(case):
 f,t,m,cfl=case;tag=f'{f}_{t}_m{m}_cfl{cfl:g}_tau8';out=D/'runs'/tag;out.mkdir(parents=True,exist_ok=True)
 cmd=[sys.executable,str(D/'reference.py'),f,t,str(m),'--cfl',str(cfl)];env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1'
 if (out/'metadata.json').exists():code=0
 else:
  r=subprocess.run(cmd,capture_output=True,text=True,env=env);(out/'stdout.txt').write_text(r.stdout);(out/'stderr.txt').write_text(r.stderr);code=r.returncode
 print(tag,code,flush=True);return {'fluid':f,'topology':t,'m':m,'cfl':cfl,'code':code,'command':cmd}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(one,cases))
(D/'fine_campaign.json').write_text(json.dumps(rows,indent=2)+'\n')
