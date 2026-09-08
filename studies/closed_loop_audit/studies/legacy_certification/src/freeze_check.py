from pathlib import Path
import hashlib,json,sys
p=Path(__file__).resolve().parents[1]
a={str(f.relative_to(p)):hashlib.sha256(f.read_bytes()).hexdigest() for name in ('src','vendor/src','config') for f in (p/name).rglob('*') if f.is_file()}
f=p/'freeze.json'
if sys.argv[1]=='freeze':
 assert not any((p/'outputs').glob('*.csv')),'Formal output exists'
 f.write_text(json.dumps(a,indent=2)+'\n')
else:assert a==json.loads(f.read_text()),'Source freeze mismatch'
print('Source freeze verified')
