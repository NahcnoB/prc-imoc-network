"""Hash compact tracked evidence and ignored raw outputs; exclude this manifest."""
from pathlib import Path
import json,hashlib,datetime
D=Path(__file__).resolve().parent;R=D.parents[1];raw=R/'results/public_gas_mass_audit'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
plan=json.loads((D/'plan.json').read_text())
checks=[]
for rel,h in plan['source_sha256'].items():
 paths=[D/'source'/rel,Path(plan['source_root'])/rel,Path(plan['same_source_verified'])/rel]
 assert all(sha(p)==h for p in paths);checks.append(dict(kind='source',path=rel,sha256=h))
for rel,h in plan['input_sha256'].items():
 fluid,sub=rel.split('/',1)
 assert sha(D/'inputs'/rel)==sha(Path(plan['input_roots'][fluid])/sub)==h
 checks.append(dict(kind='input',path=rel,sha256=h))
original_driver=Path(plan['source_root']).parent/'matched_runner.cpp'
assert sha(D/'matched_runner_original.cpp')==sha(original_driver)
exclude={'MANIFEST.json','runner_original','runner_diagnostic'}
files=[p for p in D.rglob('*') if p.is_file() and p.name not in exclude and '__pycache__' not in p.parts]
files.append(R/'docs/public_gas_mass_audit_R1.md')
entry=lambda p:dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=sha(p))
result=dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Original public ideal-gas solver preserved; global PM and separate pipe-gate sensitivity; no observer timing used.',preservation_checks=checks,original_driver_sha256=sha(original_driver),files=[entry(p) for p in sorted(files)],raw_root=str(raw.relative_to(R)),raw_files=[entry(p) for p in sorted(raw.rglob('*')) if p.is_file()],binary_sha256={n:sha(D/n) for n in ['runner_original','runner_diagnostic'] if (D/n).exists()},independent_audit_result=entry(R/'evidence/public_gas_mass_independent/results.json'))
(D/'MANIFEST.json').write_text(json.dumps(result,indent=2)+'\n')
print('Manifest:',len(files),'compact files;',len(result['raw_files']),'ignored raw files;',len(checks),'source/input preservation checks')
