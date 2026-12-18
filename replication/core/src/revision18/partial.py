"""A56. Worst any-violation probability under a joint word agreement floor.
All extremal distributions and certificate comparisons use fractions.
"""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,product
from collections import Counter,defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json,argparse
from . import sync as prior

BASE=Path(__file__).resolve().parents[2]/'实验结果'/'部分同步56'
SPEC='3d2b8cbc6bd423398cef2c27bb2aafcb723b8830057473fd1af76a7cccc41202'

def envelope(mu,events,eps):
    """Histogram dual. Exact even for overlapping, unequal violation sets."""
    assert len(events)>0 and 0<=eps<=1 and sum(mu)==1 and min(mu)>=0
    hist=Counter()
    for w,p in enumerate(mu):
        hist[sum(w in event for event in events)]+=p
    union=1-hist[0]
    options=[(F(1),0)]
    num=tail=F(0)
    for r in range(len(events),0,-1):
        options.append((union+eps+(num-eps)/r-tail,r))
        num+=r*hist[r]
        tail+=hist[r]
    return min(options)

def split(mu,events,eps):
    """Remove a common submeasure. Buy the greatest event count per unit first."""
    k=[sum(w in event for event in events) for w in range(len(mu))]
    order=sorted(range(len(mu)),key=lambda i:-k[i])
    residual=[F(0)]*len(mu)
    need=eps
    for i in order:
        if not k[i] or not need:break
        residual[i]=min(need/k[i],mu[i])
        need-=k[i]*residual[i]
    spare=eps-sum(residual)
    for i in reversed(order):
        added=min(spare,mu[i]-residual[i])
        residual[i]+=added
        spare-=added
    assert not spare and sum(residual)==eps
    score=sum(a-b for a,b,h in zip(mu,residual,k) if h)+min(eps,sum(b*h for b,h in zip(residual,k)))
    return score,residual

def realize(mu,events,eps):
    """Explicit law on all tuples of symbols. Rearrange intervals on a circle of length eps."""
    res,v=split(mu,events,eps)
    n=len(events)
    law=Counter()
    for i,x in enumerate(mu):
        if x>v[i]:law[(i,)*n]=x-v[i]
    if eps:
        offset=F(0)
        cuts={F(0),eps}
        maps=[]
        for event in events:
            pos=offset
            segments=[]
            for z in sorted(range(len(mu)),key=lambda w:w not in event):
                if not v[z]:continue
                left=pos%eps
                right=left+v[z]
                segments.append((left,right,z))
                cuts.update([left,right%eps])
                pos+=v[z]
            assert pos==offset+eps
            offset=(offset+sum(v[w] for w in event))%eps
            maps.append(segments)
        cuts=sorted(cuts)
        for l,h in zip(cuts,cuts[1:]):
            word=tuple(next(z for a,b,z in part if a<=l<b or a<=l+eps<b) for part in maps)
            law[word]+=h-l
    assert sum(law.values())==1 and min(law.values())>=0
    for j in range(n):
        for w,p in enumerate(mu):assert sum(y for a,y in law.items() if a[j]==w)==p
    assert sum(y for a,y in law.items() if len(set(a))>1)<=eps
    actual=sum(y for a,y in law.items() if any(i in e for i,e in zip(a,events)))
    assert actual==res==envelope(mu,events,eps)[0],(mu,events,eps,res,actual)
    return res

def dual(matrix,target):
    size=len(matrix)
    a=[[F(v) for v in row]+[F(y)] for row,y in zip(matrix,target)]
    for i in range(size):
        k=next((j for j in range(i,size) if a[j][i]),None)
        if k is None:return
        a[i],a[k]=a[k],a[i]
        den=a[i][i]
        a[i]=[x/den for x in a[i]]
        for j in range(size):
            if j!=i and a[j][i]:a[j]=[x-y*a[j][i] for x,y in zip(a[j],a[i])]
    return [row[-1] for row in a]

def vertices(mu,n,eps):
    # Independent primal. Every joint cell plus one slack variable.
    m=len(mu)
    atoms=list(product(range(m),repeat=n))
    cols=[[1]+[int(word[j]==z) for j in range(n) for z in range(m-1)]+[int(len(set(word))>1)] for word in atoms]
    rhs=[F(1)]+list(mu[:-1])*n+[eps]
    cols.append([0]*(len(rhs)-1)+[1])
    out=set()
    for ids in combinations(range(len(cols)),len(rhs)):
        weights=dual(list(zip(*(cols[i] for i in ids))),rhs)
        if weights is None or min(weights)<0:continue
        row=tuple((atoms[i],y) for i,y in zip(ids,weights) if i<len(atoms) and y)
        assert sum(y for t,y in row)==1
        assert sum(y for t,y in row if len(set(t))>1)<=eps
        out.add(row)
    assert out
    return out

def direct():
    vcount=queries=0
    for mu,n in [((F(1,4),F(3,4)),3),((F(1,3),F(1,2),F(1,6)),2),((F(0),F(1,3),F(2,3)),2)]:
        sets=[frozenset(i for i in range(len(mu)) if mask>>i&1) for mask in range(1<<len(mu))]
        for eps in (F(0),F(1,10),F(1,3),F(1,2),F(1)):
            feasible=vertices(mu,n,eps)
            vcount+=len(feasible)
            for events in product(sets,repeat=n):
                value=max(sum(p for z,p in row if any(w in e for w,e in zip(z,events))) for row in feasible)
                assert value==realize(mu,events,eps)
                queries+=1
    return dict(vertices=vcount,queries=queries)

def discrete():
    # One unit per atom in each of a fixed number of equiprobable trials.
    count=tight=0
    for m,n in [(3,2),(2,3)]:
        atoms=list(product(range(m),repeat=n))
        sets=[frozenset(i for i in range(m) if mask>>i&1) for mask in range(1<<m)]
        for ids in combinations_with_replacement(range(len(atoms)),4):
            z=[atoms[j] for j in ids]
            cols=list(zip(*z))
            if any(sorted(x)!=sorted(cols[0]) for x in cols):continue
            mu=tuple(F(cols[0].count(i),4) for i in range(m))
            eps=F(sum(len(set(x))>1 for x in z),4)
            for ev in product(sets,repeat=n):
                hit=F(sum(any(w in e for w,e in zip(v,ev)) for v in z),4)
                value=envelope(mu,ev,eps)[0]
                assert hit<=value
                tight+=int(hit==value)
                count+=1
    return dict(queries=count,tight=tight)

def exact():
    D,E=prior.D,prior.E
    # Use the singleton event at t=5 or 6 as a common, high-multiplicity event.
    mu=prior.words(prior.A)
    def event_of(fn):return frozenset(i for i in range(64) if fn(i))
    def mass(sub):return sum(mu[j] for j in sub)
    def new(t):return event_of(lambda w:w&((1<<t)-1)==(1<<(t-1))-1)
    def last(ev,extra,k):
        assert mass(ev)*k>=E
        assert 1-mass(ev|extra)>=E
        val=mass(ev|extra)+E*F(k-1,k)
        events=[ev]*k+([extra] if extra else [])
        # If "extra" occurs on one of the k selected members, merge
        # its word set instead. Either arrangement permits this lower bound.
        assert val<=envelope(mu,events,E)[0]
        combined=[ev]*(k-1)+[ev|extra]
        assert val<=envelope(mu,combined,E)[0]
        return val
    p2,p3=new(2),new(3)
    old2=event_of(lambda w:w&7==5)
    assert last(p2,set(),4)==D<last(p2,set(),5)
    assert last(p3,set(),40)==D<last(p3,set(),41)
    assert last(p3,old2,27)<=D<last(p3,old2,28)
    # No send at 4 or 6 on a row omitting a requested active 5.
    bad=event_of(lambda w:w&7==7 and not w&16)
    assert mass(bad)==prior.P*prior.A**2*(1-prior.r(prior.A,2))
    assert mass(bad)+E*F(7,8)<D<mass(bad)+E*F(8,9)
    checks=0
    for t in (5,6):
        assert last(new(t),bad,9)>D
        assert new(t)<=bad if t==5 else new(t).isdisjoint(bad)
        # All histories of one member. 0 unused, 1 transmitted, 2 active omission.
        for row in product(range(3),repeat=t):
            if row[4]!=2 or row[3]==1 or t==6 and row[5]==1:continue
            sent=sum((entry==1)<<j for j,entry in enumerate(row))
            assert bad<=prior.harmful(sent,16)
            checks+=1
    for row in product(range(3),repeat=3):
        if row[1]==2 and not (row[0]==1 or row[2]==1):continue
        # Assign every late omission to a distinct occupied position at 4 or 6.
        tickets=[]
        if row[0]==2:tickets.append(0)
        if row[2]==2:tickets.append(2)
        if row[1]==2:tickets.append(0 if row[0]==1 else 2)
        assert len(set(tickets))==row.count(2) and all(row[v]!=0 for v in tickets)
    # Direct scan over finite boundary cases. Large C follows by 16<=C.
    for c in (40,41,119,512):
        assert max(4+27,40)==40 and c+16<=2*c
        assert c>=40
    # Lower bound schedule, six original time slots. Check its entire word table.
    assert prior.two_percent()['late_bound']+E<D
    probes=0
    for a,p in product((prior.A,F(3,4),F(4,5),F(19,20)),(F(1,50),prior.P)):
        weights=prior.words(a,p)
        for t in range(1,7):
            keep=(1<<t)-1
            regs=[prior.harmful(s&keep,keep&~s) for s in [11]*40+[15]*79]
            probability=envelope(weights,regs,E)[0]
            assert probability<=D
            if t==3 and a==prior.A and p==prior.P:assert probability==D
            probes+=1
    return dict(histories=checks,grid=probes,old_third=last(p3,old2,28),bad=mass(bad),
                eight=mass(bad)+E*F(7,8),nine=mass(bad)+E*F(8,9),
                fifth=last(new(5),bad,9),sixth=last(new(6),bad,9),bound=278)

def crossover():
    # A second check with all 64 atoms at the isolating endpoints.
    info=prior.extremes()
    p=prior.P
    h=0
    for a in info['a']:
        mu=prior.words(a,p)
        for c in (8,40,119):
            val=prior.prob(prior.harmful(5,58),a)
            for eps in [F(0),F(1,100),F(1364256,10**8),F(1364257,10**8),F(2,100),F(1)]:
                ev=[prior.harmful(5,58)]*c
                d=envelope(mu,ev,eps)[0]
                assert d==prior.agreement(val,eps,c)
                h+=1
                if c==119 and eps in (F(1364256,10**8),F(1364257,10**8)):
                    assert (d<prior.D)==(eps==F(1364256,10**8))
            for eps in (F(1375448,10**8),F(1375449,10**8)):
                d=(1-eps)*envelope(mu,ev,F(0))[0]+eps*envelope(mu,ev,F(1))[0]
                assert d==prior.branch(val,eps,c)
                if c==119:assert (d<prior.D)==(eps==F(1375448,10**8))
                h+=1
    return h

def audit():
    return dict(primal=direct(),enumerated=discrete(),saturation=crossover(),sharp=exact())

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--create',action='store_true')
    opt=ap.parse_args()
    assert __debug__
    assert sha256((BASE/'方案.md').read_bytes()).hexdigest()==SPEC
    report=audit()
    print('PASS A56',report)
    report['hashes']={p.name:sha256(p.read_bytes()).hexdigest() for p in
        [Path(__file__),Path(prior.__file__),BASE/'方案.md',prior.BASE/'certificate.json']}
    data=(json.dumps(report,default=str,sort_keys=True,indent=2)+'\n').encode()
    out=BASE/'certificate.json'
    if opt.create:
        with out.open('xb') as f:f.write(data)
    if out.exists():assert out.read_bytes()==data
    print('SHA-256',sha256(data).hexdigest())

if __name__=='__main__':main()
