from pathlib import Path
import subprocess,json,time
D=Path(__file__).resolve().parent;rows=[]
for m in [16,32,64]:
 name=f'positive_extrema_m{m}';out=D/'runs'/name;out.mkdir(exist_ok=True)
 cmd=[str(D/'harness/periodic_runner'),'--topology','periodic','--eos','linear','--fluid','ng','--m',str(m),'--cfl','2','--friction','0.01','--initial-M','50','--initial-amplitude','10000','--output-tau','2.1,4.3,6.5,7.7','--table',str(D/'harness/ng_eos.csv'),'--out',str(out)]
 start=time.time()
 with (out/'stdout.txt').open('w') as a,(out/'stderr.txt').open('w') as b:r=subprocess.run(cmd,stdout=a,stderr=b)
 rows.append(dict(name=name,command=cmd,returncode=r.returncode,elapsed=time.time()-start));(D/'positive_execution.json').write_text(json.dumps(rows,indent=2)+'\n');print(name,r.returncode,round(time.time()-start,2),flush=True)
 if r.returncode:raise RuntimeError((out/'stderr.txt').read_text())
