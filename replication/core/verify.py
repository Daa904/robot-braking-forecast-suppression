"""Verify a relocated archive. No installs, network, writing or solver required."""
from argparse import ArgumentParser
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
import json,subprocess,sys,time
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R/'src'))

def run(where,*args):
    print('checking',where,*args,flush=True)
    subprocess.run([sys.executable,'-B','-X','utf8',*args],cwd=R/where,check=True)

def example(path,second):
    from revision17 import random_certificate as rc
    # Decimal rationals. The same box and first two target values appear in both paths.
    d,v,b,u,p=F(8),F(7,5),F(1),F(3,10),F(73,10)
    box=(d-F(18,100),d+F(18,100),v-F(6,100),v+F(6,100),b-F(1,10),b+F(1,10))
    f=[F(k,1000) for k in (2135,2517,2899,3281,3663,4045)]
    g=[z+F(9,100) for z in f]
    assert all(x<y for x,y in zip(g,f[1:]))
    def h(y,d=d,v=v,b=b):
        return min(d/v-v/(2*b),max(F(0),(d-u*y-((v-u)**2+u*u)/(2*b))/(v-u)))
    y=[p+F(k,1000)*(v-u)/u for k in path['advances_ms']]
    assert all(g[-1]<h(z)<h(p)<6 for z in y)
    assert [(h(p)-h(z))*1000 for z in y]==path['advances_ms']
    # The smallest unclipped time occurs at (d-,v+,b-), since its numerator
    # stays positive there. The upper clamp has its minimum there too.
    dl,_,_,vh,bl,_=box
    assert dl>vh**2/(2*bl) and dl>u*max(y)+((vh-u)**2+u*u)/(2*bl)
    earliest=[max(t,h(z,dl,vh,bl)) for t,z in zip(f,y)]
    assert g[2]<earliest[1]
    seen=[]
    for length in range(1,7):
        kept=[j for j in (0,second) if j<length]
        guards={i:[j for j in kept if y[j]>=y[i] and (j<i or g[j]<=earliest[i])]
                for i in range(length) if i not in kept}
        event=sum(1<<w for w in range(64)
                  if any(not (w>>i&1) and all(w>>j&1 for j in keep) for i,keep in guards.items()))
        assert rc.safe(event)
        seen.append(str(F(sum(v for w,v in enumerate(rc.MASS) if event>>w&1),rc.UNIT)))
    return dict(box=list(map(str,box)),f=list(map(str,f)),y=list(map(str,y)),h0=str(h(p)),
                h_min=str(h(max(y))),latest=str(g[-1]),earliest_2=str(earliest[1]),
                suffix_minimal=[1,second+1],sufficient_bounds=seen)


def certificate34():
    sys.path.insert(0,str(R/'legacy'))
    from revision17 import random_certificate as rc
    import word_algebra as wa
    out=rc.prove()
    assert wa.columns()==tuple(rc.COEFF)
    assert wa.test()==2688
    gains=[]
    for k in (1,2,3):
        r=rc.P+(1-rc.P)*((rc.A-rc.P)/(1-rc.P))**k
        gains.append(rc.P*(1-rc.A*r))
    assert min(gains[1:])>rc.DELTA
    witnesses=[example(path,k) for path,k in zip(out['paths'],(1,2),strict=True)]
    assert witnesses[0]['y'][:2]==witnesses[1]['y'][:2]
    out.update(force=[str(x) for x in gains],braking=witnesses)
    return out

def verify():
    if not __debug__:raise RuntimeError('Python assertions must be enabled.')
    sums=json.loads((R/'checksums.json').read_bytes())
    for name,tag in sums.items():
        f=R/name
        assert f.resolve().is_relative_to(R) and sha256(f.read_bytes()).hexdigest()==tag,name
    print('PASS',len(sums),'SHA-256 digests',flush=True)

if __name__=='__main__':
    start=time.perf_counter()
    p=ArgumentParser()
    p.add_argument('--all',action='store_true',help='regenerate every listed numerical batch')
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--proofs',action='store_true',help='also run the full channel phase proof')
    args=p.parse_args()
    verify()
    run('legacy','-S','verify.py')
    for name in ('manual','check_finite','check_map','joint_limit','permutation','team_mass','reversal','terminal','sync','partial','stair'):
        run('src','-m','revision18.'+name)
    run('.','estimates.py',*(['--all'] if args.all else []))
    if args.all or args.proofs:
        stored=json.loads((R/'实验结果/随机计数34/certificate.json').read_bytes())
        assert json.loads(json.dumps(certificate34()))==stored
        print('PASS original 12/7 upper and lower certificates',flush=True)
        run('src','-m','revision18.proof')
        run('src','-m','revision18.audit')
    run('legacy','rerun.py','--all' if args.all else '--quick')
    run('.','replicate.py','--jobs',str(args.jobs),*(['--all'] if args.all else []))
    verify()
    print('PASS',('all listed batches' if args.all else 'smoke test'),'elapsed s',round(time.perf_counter()-start,1))
