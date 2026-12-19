"""Optional offline Webots R2027a execution on Windows. Supply the Webots executable path."""
from pathlib import Path
import argparse,csv,hashlib,io,json,os,shutil,socket,subprocess,sys,gzip
HERE=Path(__file__).resolve().parent
CASES=[(p,s) for p in (5,10,20) for s in range(0,p,5)]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(exe,out,pilot):
    assert exe.name.lower()=='webots.exe' and exe.is_file() and __debug__
    assert not out.exists()
    world=HERE/'worlds'/'replay.wbt'
    controller=HERE/'controllers'/'pulse'/'pulse.py'
    files=[world,controller,HERE/'PLAN.md',HERE/'scenes.json']
    ids=[sha(f) for f in files]
    assert world.read_text(encoding='utf8').count('RotationalMotor {')==60
    out.mkdir(parents=True)
    print(out,flush=True)
    for index,(period,phase) in enumerate([(20,0)] if pilot else CASES):
        tasks=subprocess.run(['tasklist.exe','/FO','CSV','/NH'],capture_output=True,
                    creationflags=subprocess.CREATE_NO_WINDOW,timeout=20,check=True)
        assert not any(r and r[0].lower() in ('webots.exe','webots-bin.exe') for r in
                csv.reader(io.StringIO(tasks.stdout.decode('utf8','replace')))),'Webots occupied'
        assert shutil.disk_usage(out).free>2_000_000_000
        port=24580+index+20*int(pilot)
        with socket.socket() as s:s.bind(('127.0.0.1',port))
        child=out/f'p{period:02}-{phase:02}'
        child.mkdir()
        shutil.copyfile(HERE/'scenes.json',child/'scenes.json')
        env=dict(os.environ,BRAKE_RUN=str(child),BRAKE_PERIOD=str(period),BRAKE_PHASE=str(phase),
            PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')
        info=subprocess.STARTUPINFO()
        info.dwFlags|=subprocess.STARTF_USESHOWWINDOW
        info.wShowWindow=subprocess.SW_HIDE
        with (child/'webots.log').open('xb') as f:
            proc=subprocess.run([str(exe),'--batch','--minimize','--mode=fast','--no-rendering',
                '--stdout','--stderr',f'--port={port}',str(world)],cwd=HERE,env=env,stdout=f,
                stderr=subprocess.STDOUT,startupinfo=info,creationflags=subprocess.CREATE_NO_WINDOW,timeout=150)
        assert proc.returncode==0 and [sha(f) for f in files]==ids
        assert len(gzip.decompress((child/'body.gz').read_bytes()))==6500*15*6*8
        for i in range(15):assert len(gzip.decompress((child/f'command-{i:02}.gz').read_bytes()))==6500*8
        meta=dict(inputs=ids,physics_ms=1,period=period,phase=phase,status=proc.returncode,
            traces={x.name:sha(x) for x in sorted(child.iterdir()) if x.suffix in ('.gz','.json')},
            exe=sha(exe),binary=sha(exe.with_name('webots-bin.exe')))
        (child/'meta.json').write_text(json.dumps(meta,indent=2,sort_keys=True)+'\n',encoding='utf8',newline='\n')
        print('PASS',child.name,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('webots',type=Path)
    a.add_argument('out',type=Path)
    a.add_argument('--pilot',action='store_true')
    args=a.parse_args()
    run(args.webots.resolve(),args.out.resolve(),args.pilot)
