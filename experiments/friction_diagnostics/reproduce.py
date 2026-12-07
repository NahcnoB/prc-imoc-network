"""Re-run stored command records into a new destination; never overwrite old runs."""
from pathlib import Path
import argparse,json,subprocess,shutil
D=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);ap.add_argument('--groups',default='core,extension,linear,periodic,positive');a=ap.parse_args()
out=Path(a.out).resolve();out.mkdir(parents=True,exist_ok=True)
files={'core':'control_execution.json','linear':'linear_drag_execution.json','periodic':'periodic_shifted_execution.json','positive':'positive_execution.json'}
records=[]
for group in a.groups.split(','):
 if group=='extension':
  records.append(dict(name='linear_pipe_f0.01_m128_cfl2',command=[str(D/'harness/network_runner'),'--fluid','ng','--topology','pipe','--friction','0.01','--m','128','--cfl','2','--eos','linear','--table',str(D/'harness/ng_eos.csv'),'--out','unused']))
 else: records.extend(json.loads((D/files[group]).read_text()))
for r in records:
 name=r['name'];dest=out/name
 if dest.exists():raise RuntimeError('Refuse to overwrite '+str(dest))
 cmd=list(r['command']);cmd[0]=str(D/'harness'/Path(cmd[0]).name);cmd[cmd.index('--out')+1]=str(dest);cmd[cmd.index('--table')+1]=str(D/'harness/ng_eos.csv')
 dest.mkdir();(dest/'command.json').write_text(json.dumps(cmd,indent=2)+'\n')
 with (dest/'stdout.txt').open('w') as so,(dest/'stderr.txt').open('w') as se:subprocess.run(cmd,check=True,stdout=so,stderr=se)
 if 'linear_drag' in name:shutil.copy2(D/'linear_drag_model.json',dest/'actual_source.json')
 print(name,flush=True)
