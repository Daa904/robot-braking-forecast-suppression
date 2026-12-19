"""Offline verification of the v2.3 manuscript extension, with optional full replay."""
from pathlib import Path
from hashlib import sha256
from statistics import mean,stdev
from math import atan,cos,sin,pi,sqrt,fsum
import argparse,csv,json,os,sys,subprocess,shutil,tempfile

HERE=Path(__file__).resolve().parent
R=HERE/'results'
T=R/'tables'
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
env.pop('CORE',None)
def read(p):
    with p.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def load(p):return json.loads(p.read_bytes())
def manifest():
    n=0
    for line in (HERE/'SHA256SUMS').read_text(encoding='utf8').splitlines():
        expected,key=line.split('  ',1)
        target=(HERE/key).resolve()
        assert target.is_relative_to(HERE) and sha256(target.read_bytes()).hexdigest()==expected,key
        n+=1
    assert n>360
    print('PASS',n,'revision file checksums',flush=True)
def compare(a,b):
    assert a.read_bytes()==b.read_bytes(),(a,b)

def critical():
    # Integrate the Student density via t=sqrt(63)*tan(theta). The integrand
    # becomes cos(theta)^62, which has a two-step reduction formula.
    def integral(z):
        val=z
        c,s=cos(z),sin(z)
        for k in range(2,63,2):val=((k-1)*val+c**(k-1)*s)/k
        return val
    lo,hi=0.,10.
    cutoff=(1-.05/8)*integral(pi/2)
    for _ in range(60):
        mid=(lo+hi)/2
        if integral(atan(mid/sqrt(63)))<cutoff:lo=mid
        else:hi=mid
    return (lo+hi)/2

def claims():
    b={r['rule']:r for r in read(T/'baseline.csv')}
    assert len(b)==12 and all(int(x['positive_minima'])==181991 for x in b.values())
    assert sum(int(b[k]['worst_branch_over']) for k in ['G2','H','R','L'])==0
    assert int(b['Dfit']['over'])==26509 and int(b['D14']['over'])==0
    assert [int(b[k]['matches']) for k in 'HRL']==[181571,175510,178447]
    assert [round(float(b[k]['max_ratio']),9) for k in 'HRL']==[2,round(12/7,9),round(12/7,9)]
    assert (int(b['L']['sent7'])-int(b['H']['sent7']))==7*985
    assert load(R/'calibration.json')['chosen']==dict(ms=70,timeout=400,L_count7=422847,baseline=60390,n=65536)
    st=read(T/'boxstress.csv')
    assert [sum(int(r['fail']) for r in st if r['rule']==k) for k in ['D14','Dfit']]==[13,74509]
    assert [int(r['over']) for r in read(T/'mismatch.csv')]==[0,9419,10841]
    pairs=read(T/'differences.csv')
    assert len(pairs)==64 and sum(int(r['risk_up']) for r in pairs)==130
    for key,digits,expect in [('sends_per1000',3,[1.879,1.772,1.986]),('avoided_per_million',2,[5.46,4.45,6.48])]:
        obs=[float(a[key]) for a in pairs]
        assert min(obs)>0
        d=critical()*stdev(obs)/8
        assert [round(mean(obs)+i*d,digits) for i in [0,-1,1]]==expect
        print('PASS paired mean and approximate simultaneous bounds',key,expect,flush=True)
    values=read(T/'tails.csv')
    for pop,sample in [('all',[13.665,1.346,1.215,.782,.171]),('active',[33.299,3.877,3.499,2.253,.493])]:
        r,=[r for r in values if r['rule']=='L' and r['population']==pop]
        assert [round(float(r['gt%d_per1000'%t]),3) for t in (10,20,40,100,250)]==sample
        if pop=='all':
            assert round(float(r['switch_per1000'])*1000,2)==9.69 and round(float(r['switch_mean_ms']),2)==36.65
    rt=load(R/'runtime.json')
    for k in 'HRL':
        q=rt['results'][k]
        assert q['all']['n']==3145728==sum(q[u]['n'] for u in ['inactive','ordinary','joint'])
        assert q['joint']['n']==sum(j[k]['joint'] for j in rt['batches'])
        assert q['all']['max_us']==max(j[k]['max_ns'] for j in rt['batches'])/1000<9000
        assert q['missed_service']==q['missed_reserve']==0
    data=read(R/'bit/bit-groups.csv')
    assert len(data)==2048 and sum(int(t['sent']) for t in data)==997749
    unit=200*380**5
    assert max(int(t['bill']) for t in data)*100<=3*unit
    assert round(mean(int(t['bill']) for t in data)*100/unit,5)==2.60162
    assert [round(100*mean(float(t[k]) for t in data),3) for k in
           ('base','mean_0','mean_10','mean_25','mean_50','mean_100','shuffle')]==[1.204,1.093,1.117,1.152,1.206,1.302,1.208]
    assert [sum(sign*(float(t['base'])-float(t['mean_0']))>1e-14 for t in data) for sign in [1,-1]]==[332,21]
    print('PASS observed risks, prefix failures, tails, timing summary, group outcomes and charges',flush=True)
def call(script,*args):
    c=[sys.executable,'-B','-X','utf8',str(HERE/script),*map(str,args)]
    p=subprocess.run(c,cwd=HERE,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,encoding='utf8')
    if p.returncode:print(p.stdout[-3000:],file=sys.stderr,flush=True)
    p.check_returncode()
    print(script,p.stdout.strip().splitlines()[0][:150],flush=True)
def run(root,all_batches,jobs):
    call('horizon.py',root/'horizon.csv')
    compare(root/'horizon.csv',T/'horizon.csv')
    call('witnesses.py')
    for name in ('actuator','phase'):
        dest=root/name
        call(name+'/analyze.py',HERE/name/'traces',dest)
        for fname in ['events.csv','delays.csv']:compare(dest/fname,HERE/name/'tables'/fname)
    phase=read(root/'phase/delays.csv')
    for p in (5,10,20):
        rr=[r for r in phase if int(r['period'])==p]
        assert [int(r['phase']) for r in rr if int(r['command_ms'])>20]==[p-2]
        if p==20:assert [int(r['phase']) for r in rr if int(r['body1_ms'])>20]==[6,7]
    main=root/'main'
    main.mkdir()
    shutil.copyfile(R/'runtime.json',main/'runtime.json')
    if not all_batches:shutil.copyfile(R/'calibration.json',main/'calibration.json')
    count=64 if all_batches else 1
    call('matched.py',main,'--jobs',jobs,'--end',count)
    compare(main/'calibration.json',R/'calibration.json')
    for i in range(count):compare(main/'batches'/f'{i:02}.json',R/'batches'/f'{i:02}.json')
    print('PASS',count,'regenerated traffic batches, all 64 words and sampled timing masks',flush=True)
    if all_batches:
        out=root/'tables'
        out.mkdir()
        call('report.py',main,out)
        call('stress.py',main,out/'boxstress.csv',jobs)
        for f in sorted(T.iterdir()):
            if f.name!='horizon.csv':compare(out/f.name,f)
        (root/'bit').mkdir()
        call('noise.py',root/'bit',jobs)
        for f in ['bit-groups.csv','bit-sweep.csv']:compare(root/'bit'/f,R/'bit'/f)
        print('PASS regenerated rate fit, 524288 approaches, 2048 groups and all extension tables')
    else:
        print('For a complete numerical replay use --all. See README.md for new timing or physics runs.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Please enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--all',action='store_true')
    p.add_argument('--output',type=Path,help='Keep rerun data in a new directory')
    p.add_argument('--summary-only',action='store_true',help='No NumPy required')
    opt=p.parse_args()
    assert opt.jobs>=1 and not (opt.all and opt.summary_only)
    manifest()
    claims()
    if not opt.summary_only:
        if opt.output:
            out=opt.output.resolve()
            assert not out.exists() and not out.is_relative_to(HERE)
            out.mkdir(parents=True)
            run(out,opt.all,opt.jobs)
        else:
            with tempfile.TemporaryDirectory(prefix='forecast-') as temp:run(Path(temp),opt.all,opt.jobs)
    print('PASS verification complete')
