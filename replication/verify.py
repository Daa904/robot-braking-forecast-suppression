from pathlib import Path
import hashlib, json, sys, subprocess
ROOT=Path(__file__).resolve().parent
def verify():
    h=json.loads((ROOT/'SHA256.json').read_bytes())
    for fname,code in h.items():
        dest=ROOT/fname
        assert dest.resolve().is_relative_to(ROOT)
        assert hashlib.sha256(dest.read_bytes()).hexdigest()==code,fname
    print('PASS',len(h),'outer digests',flush=True)
if __name__=='__main__':
    if not __debug__:raise ValueError('Remove -O')
    verify()
    python=[sys.executable,'-B','-X','utf8']
    subprocess.run(python+['bit_value.py','--pairs',str(ROOT/'core/data/webots34/pairs.csv')],cwd=ROOT/'signal',check=True)
    for prog in ('capacity','audit_capacity'):
        subprocess.run(python+[prog+'.py'],cwd=ROOT/'curve',check=True)
    subprocess.run(python+['bounded_means.py'],cwd=ROOT/'fresh',check=True)
    args=[q for q in sys.argv[1:] if q not in ('--fresh-only','--curve-only','--proofs')]
    subprocess.run(python+['independent.py',*args],cwd=ROOT/'fresh',check=True)
    if '--fresh-only' not in sys.argv and '--curve-only' not in sys.argv:
        subprocess.run(python+['verify.py',*sys.argv[1:]],cwd=ROOT/'core',check=True)
    verify()
