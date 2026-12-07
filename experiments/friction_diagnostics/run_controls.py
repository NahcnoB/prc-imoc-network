from pathlib import Path
import subprocess,json,time,hashlib,sys
D=Path(__file__).resolve().parent
jobs=[]
for topology,friction,cfl in [('star',.01,2),('pipe',.01,2),('star',.01,1),('star',0.,2),('pipe',0.,2)]:
 for m in [16,32,64]:
  jobs.append(dict(topology=topology,friction=friction,cfl=cfl,m=m,eos='linear'))
jobs.append(dict(topology='star',friction=.01,cfl=2,m=16,eos='heos'))
(D/'control_plan.json').write_text(json.dumps(jobs,indent=2)+'\n')
results=[]
for j in jobs:
 name=f"{j['eos']}_{j['topology']}_f{j['friction']:g}_m{j['m']}_cfl{j['cfl']:g}"
 out=D/'runs'/name
 if (out/'run.json').exists(): print('existing',name,flush=True);continue
 cmd=[str(D/'harness/network_runner'),'--fluid','ng','--topology',j['topology'],'--friction',str(j['friction']),'--m',str(j['m']),'--cfl',str(j['cfl']),'--eos',j['eos'],'--table',str(D/'harness/ng_eos.csv'),'--out',str(out)]
 out.mkdir(parents=True,exist_ok=True)
 start=time.time()
 with (out/'stdout.txt').open('w') as so,(out/'stderr.txt').open('w') as se:r=subprocess.run(cmd,stdout=so,stderr=se)
 record=dict(**j,name=name,returncode=r.returncode,elapsed=time.time()-start,command=cmd)
 results.append(record);(D/'control_execution.json').write_text(json.dumps(results,indent=2)+'\n')
 print(name,r.returncode,round(record['elapsed'],2),flush=True)
 if r.returncode: raise RuntimeError((out/'stderr.txt').read_text())
