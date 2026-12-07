from pathlib import Path
import subprocess,json,hashlib,time,argparse
D=Path(__file__).resolve().parent;R=D.parents[1]
p=argparse.ArgumentParser();p.add_argument('--include-neighbors',action='store_true');p.add_argument('--out',type=Path,default=R/'results/public_gas_mass_audit');a=p.parse_args()
plan=json.loads((D/'plan.json').read_text());a.out.mkdir(parents=True,exist_ok=True)
for rel,h in plan['source_sha256'].items():assert hashlib.sha256((D/'source'/rel).read_bytes()).hexdigest()==h
records=[]
for c in plan['configs']:
 if not c['primary'] and not a.include_neighbors:continue
 for variant in ['original','diagnostic']:
  out=a.out/(c['name']+('_noaudit' if variant=='original' else ''))
  if out.exists():raise RuntimeError('Refuse existing output '+str(out))
  cmd=[str(D/f'runner_{variant}'),'--case',str(D/'inputs'/c['fluid']),'--method',c['method'],'--dt',format(c['dt'],'.17g'),'--duration','86400','--output',str(out)]
  if variant=='diagnostic':cmd.append('--audit')
  started=time.time();r=subprocess.run(cmd,text=True,capture_output=True)
  if not out.exists():out.mkdir()
  (out/'stdout.txt').write_text(r.stdout);(out/'stderr.txt').write_text(r.stderr)
  rec=dict(name=c['name'],variant=variant,command=cmd,returncode=r.returncode,elapsed_with_diagnostics_not_for_timing=time.time()-started,executable_sha256=hashlib.sha256(Path(cmd[0]).read_bytes()).hexdigest())
  records.append(rec);(D/'execution.json').write_text(json.dumps(records,indent=2)+'\n');print(c['name'],variant,r.returncode,round(time.time()-started,2),flush=True)
  if r.returncode:raise RuntimeError(r.stderr)
