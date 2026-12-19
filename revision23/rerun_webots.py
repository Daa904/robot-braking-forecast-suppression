"""Optional fresh simulation on Windows with local Webots R2027a and this Python."""
from pathlib import Path
import argparse,os,sys,shutil,subprocess,csv
ROOT=Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path,help='Full path of the installed webots.exe')
    p.add_argument('output',type=Path,help='New directory for this run')
    p.add_argument('--select',choices=['actuator','phase','both'],default='both')
    p.add_argument('--pilot',action='store_true',help='One 20 ms, zero-offset block per world')
    args=p.parse_args()
    assert __debug__ and os.name=='nt'
    exe=args.exe.resolve(strict=True)
    assert exe.name.lower()=='webots.exe' and exe.is_file()
    root=args.output.resolve()
    assert not root.exists() and not root.is_relative_to(ROOT)
    root.mkdir(parents=True)
    for name in ('actuator','phase') if args.select=='both' else (args.select,):
        here=root/name
        for f in ('PLAN.md','scenes.json','worlds/replay.wbt','controllers/pulse/pulse.py','run.py','analyze.py'):
            (here/f).parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(ROOT/name/f,here/f)
        # Local launch configuration belongs only in the user's new output folder.
        (here/'controllers/pulse/runtime.ini').write_text(
            '[python]\nCOMMAND = '+Path(sys.executable).as_posix()+'\n',encoding='utf8')
        opt=['--pilot'] if args.pilot else []
        for params in [('run.py',exe,here/'traces'),('analyze.py',here/'traces',here/'tables')]:
            subprocess.run([sys.executable,'-B','-X','utf8',*map(str,params),*opt],cwd=here,check=True)
        def rows(path):
            with path.open(encoding='utf8',newline='') as stream:return list(csv.DictReader(stream))
        def key(r):return (r['period'],r['phase'],r['case'])
        original={key(r):r for r in rows(ROOT/name/'tables/delays.csv')}
        replay=rows(here/'tables/delays.csv')
        assert len(replay)==(5 if opt else 35)
        changes=[]
        for row in replay:
            ref=original[key(row)]
            assert row['command_ms']==ref['command_ms']
            if ref!=row:changes.append(key(row))
        print('PASS',name,len(replay),'command gaps. Different velocity crossings:',len(changes),changes)
        if changes:print('Inspect the generated event tables. Rigid-body integration can depend on the platform.')
if __name__=='__main__':main()
