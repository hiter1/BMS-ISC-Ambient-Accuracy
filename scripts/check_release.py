"""Check release bytes with the Python standard library only."""
from pathlib import Path
import hashlib,json
ROOT=Path(__file__).resolve().parents[1]
m=json.loads((ROOT/'MANIFEST.json').read_text())
errors=[]
for name,expected in m['files_sha256'].items():
    p=ROOT/name
    if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:errors.append(name)
if errors:raise SystemExit('Missing or changed files: '+', '.join(errors))
print('Verified',len(m['files_sha256']),'release files. Outputs and caches are excluded.')
