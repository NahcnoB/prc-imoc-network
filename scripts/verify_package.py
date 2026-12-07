#!/usr/bin/env python3
"""Verify distributed allowlist and hashes; never print suspected secret values."""
from pathlib import Path
import ast,hashlib,json,re,sys
R=Path(__file__).resolve().parents[1];m=json.loads((R/'MANIFEST.json').read_text());bad=[]
for f in m['files']:
 p=R/f['path']
 if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=f['sha256']:bad.append(f['path'])
 if p.suffix=='.py':ast.parse(p.read_text(),filename=f['path'])
 if p.suffix=='.json':json.loads(p.read_text())
 data=p.read_bytes()
 if (b'/' + b'Users/') in data:bad.append(f['path']+' [personal path]')
 if re.search(rb'(?:gh[pousr]_[A-Za-z0-9]{30,}|-----BEGIN (?:RSA |OPENSSH )?PRIVATE KEY-----|AKIA[A-Z0-9]{16})',data):bad.append(f['path']+' [credential-like pattern]')
 if any(x in p.parts for x in ('.git','private','reviews','__pycache__')):bad.append(f['path']+' [excluded directory]')
if bad:raise SystemExit('Audit failed: '+', '.join(bad))
print('PASS',len(m['files']),'distributed files: hashes, Python syntax, JSON and restricted patterns.')
