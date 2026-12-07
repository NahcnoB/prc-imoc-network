#!/usr/bin/env python3
"""Check exactly the exported source candidate, excluding local build outputs."""
from pathlib import Path
import hashlib, json

root = Path(__file__).resolve().parents[1]
manifest = json.loads((root/'MANIFEST.json').read_text())
expected = {item['path']: item for item in manifest['files']}
actual = {p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file()
          and not any(x in {'build', '.git', '__pycache__'} for x in p.relative_to(root).parts)}
assert actual == set(expected)|{'MANIFEST.json'}, 'Candidate contains missing or unexpected files'
for name, item in expected.items():
    p = root/name
    assert not p.is_symlink(), 'Unexpected symlink: '+name
    assert hashlib.sha256(p.read_bytes()).hexdigest() == item['sha256'], 'Hash mismatch: '+name
print('PASS: '+str(len(expected))+' allowlisted files match MANIFEST.json')
