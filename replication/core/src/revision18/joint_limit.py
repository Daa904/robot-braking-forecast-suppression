"""A42. Direct proof of the three large-group ceilings and exact small-group audits."""
from __future__ import annotations
from fractions import Fraction as F
from math import prod
from pathlib import Path
from hashlib import sha256
from argparse import ArgumentParser
import json
from . import profiles as p
from . import finite as c
from . import bounded as b

def digest(path):return sha256(Path(path).read_bytes()).hexdigest()

def realization():
    # A positive-width family of repeated, early targets passes the guard
    # requirement for ANY choice of the other retained positions.
    dl,dh,vl,vh,bl,bh=box=tuple(map(F,('8.72','9.08','1.30','1.42','.9','1.1')))
    initial=F(73,10)
    low,high=F('7.59'),F('7.61')
    dates=tuple(F(2)+F(2*i,5)+F(32,125) for i in range(6))
    early=min(dl/vh-vh/(2*bl),(dl-c.U*high-((vh-c.U)**2+c.U**2)/(2*bl))/(vh-c.U))
    assert early>dates[-1]+c.X+F(1,10**12)
    assert dh/vl-vl/(2*bh)<F('6.55')
    assert c.U*(high-low)/(vl-c.U)<c.T
    d,v,a=F('8.9'),F('1.36'),F(1)
    def h(t):
        return min(d/v-v/(2*a),(d-c.U*t-((v-c.U)**2+c.U**2)/(2*a))/(v-c.U))
    gain=h(initial)-h(low)
    assert gain>c.T
    case=box,initial,(low,high)*3,dates
    active,guards=b.facts(case)
    assert active==63 and set(guards)=={63}
    checked=0
    for n in range(1,7):
        data=c.rational(case,n)
        for mask in range(1<<(n-1)):
            omitted=2*mask
            sent=((1<<n)-1)^omitted
            # All other slots lost, at least one omitted slot successful.
            assert F(c.direct(data,sent,(d,v,a)),c.DEN)==p.bill(n,omitted,p.LOW)
            checked+=1
    return dict(box=box,initial=initial,range=[low,high],dates=dates,early=early,
            center_gain=gain,min_gain_rounds=6,word_profiles=checked)

def direct(kind,robust):
    limits=list(p.single_limits(kind,robust))
    # Costs when one particular slot is the only success in the prefix.
    # For h>=3 the same cost applies to every past noninitial omission.
    rows=[]
    for h in range(2,7):
        a=max(p.LOW,F(h-2,h-1)) if robust else p.LOW
        k=p.P*a**(h-2)*(1-a)
        w=p.P**2/(1-p.P)*p.LOW**(h-3)*(1-p.LOW)**2 if h>=3 else F(0)
        assert k==p.bill(h,1<<(h-1),a)
        for j in range(2,h):assert p.bill(h,1<<(j-1),p.LOW)==w
        rows.append(dict(t=h,k=k,w=w,individual=limits[h-1]))
    fourth=4*(rows[2]['k']+rows[2]['w'])
    assert fourth==F(1,20)*(4*p.LOW**2*(1-p.LOW)+4*p.LOW*(1-p.LOW)**2/19)>p.DELTA
    # Attainability on distinct members: all other slots actually sent.
    loads=limits.copy()
    if kind=='any':loads[3]-=1
    bound=sum(loads)
    assert bound==19+int(kind=='ind')+int(not robust)
    masks=tuple(1<<j for j,n in enumerate(loads) for i in range(n))
    for r in rows:
        h=r['t']
        worst=p.total([r['k']]*loads[h-1]+[r['w']]*sum(loads[:h-1]),kind)
        assert worst<=p.DELTA
        r['upper']=worst
    assert p.certify(masks,kind,robust) is not None
    return dict(naive=sum(limits),upper=bound,loads=loads,fourth=fourth,rows=rows)

def shared():
    # With one send a third active omission is at distance >=3.
    a=p.LOW
    gap=p.P*(1-p.P)*(1-((a-p.P)/(1-p.P))**3)
    assert gap>p.DELTA
    # p(alpha-alpha^5) <= .04 / fourth_root(5) < delta.
    assert F(4,100)**4<5*p.DELTA**4
    return dict(single_gap=gap,upper='4 min(m,C)',capacity={256:500,512:492,1024:476},
                simultaneous_limit='p*(alpha-alpha^5)')

def record(args):
    assert __debug__ and digest(p.BASE/'方案.md')==p.SPEC
    tests=sum(p.word_check(n,a,loss) for n in range(1,7) for a in p.NEEDED for loss in [F(1,50),p.P])
    report=dict(single=realization(),shared=shared(),word_checks=tests,
         code={k.name:digest(k) for k in map(Path,[__file__,p.__file__,c.__file__,b.__file__])},
         protocol=p.SPEC)
    for kind in ['any','ind']:
        for robust in (True,False):
            tag=kind+('_range' if robust else '_point')
            proof=direct(kind,robust)
            data=p.solve(kind,robust,args.trace)
            assert data['frontier'][-1]['score']==proof['upper']
            assert data['frontier'][0]['score']==4
            report[tag]=dict(**data,direct=proof)
            print(tag,[(r['links'],r['score']) for r in data['frontier']],flush=True)
    path=p.BASE/'proof.json'
    val=(json.dumps(report,sort_keys=True,indent=2,default=str)+'\n').encode()
    if args.create and not path.exists():
        with path.open('xb') as f:f.write(val)
    assert path.read_bytes()==val
    print('PASS A42',tests,report['single']['word_profiles'],digest(path))

if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--create',action='store_true')
    parser.add_argument('--trace',action='store_true')
    record(parser.parse_args())
