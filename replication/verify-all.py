from pathlib import Path
from argparse import ArgumentParser
import sys,subprocess,json,hashlib
ROOT=Path(__file__).resolve().parent
def verify():
    records=json.loads((ROOT/'integrity.json').read_bytes())
    for path,expected in records.items():
        p=ROOT/path
        assert p.resolve().is_relative_to(ROOT)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==expected,path
    print('PASS 2.0 checksums',len(records),flush=True)
def call(*args):
    print('running',*args,flush=True)
    subprocess.run([sys.executable,'-B','-X','utf8',*args],cwd=ROOT,check=True)
if __name__=='__main__':
    if not __debug__:raise ValueError('Use Python without -O')
    ap=ArgumentParser()
    ap.add_argument('--all',action='store_true')
    ap.add_argument('--range-only',action='store_true')
    ap.add_argument('--jobs',type=int,default=3)
    opt=ap.parse_args()
    verify()
    call('range/audit_range.py')
    if not opt.range_only:
        args=['--jobs',str(opt.jobs)]+(['--all'] if opt.all else [])
        call('range/rebuild.py',*args)
        if opt.all:call('paired/paired_dependence.py','--package','.','--dest','paired/data','--jobs',str(opt.jobs))
        call('verify.py',*args)
    verify()
    print('PASS ranges, input controls and selected calculations')
