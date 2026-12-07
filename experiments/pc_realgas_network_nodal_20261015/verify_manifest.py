from pathlib import Path
import hashlib,json
D=Path(__file__).resolve().parent
m=json.loads((D/'MANIFEST.json').read_text());bad=[]
for f in m['files']:
 p=D/f['path']
 if not p.is_file() or p.stat().st_size!=f['bytes'] or hashlib.sha256(p.read_bytes()).hexdigest()!=f['sha256']:bad.append(f['path'])
if bad:raise SystemExit('Failed: '+', '.join(bad))
print('PASS:',len(m['files']),'files; every recorded byte length and SHA256 matches.')
