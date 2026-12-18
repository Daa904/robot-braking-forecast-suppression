"""A39. Enumerate every Boolean table independently. No project dependencies."""
from __future__ import annotations
from itertools import product
from fractions import Fraction as F
from math import prod
from random import Random
from . import bounded as b
from . import finite as c

def logic():
    # Direct per-word computation using counts of transitions, opposite enumeration.
    mass={}
    for w in product([0,1],repeat=6):
        transitions=list(zip(w,w[1:]))
        p=F(1 if w[0] else 19,20)
        p*=F(187,190)**transitions.count((0,0))*F(3,190)**transitions.count((0,1))
        p*=F(3,10)**transitions.count((1,0))*F(7,10)**transitions.count((1,1))
        mass[frozenset(i for i,x in enumerate(w) if x)]=p
    assert sum(mass.values())==1 and all(c.MASS[sum(1<<i for i in w)]==v*c.DEN for w,v in mass.items())
    rows=[]
    for n in range(1,7):
        stats=dict(n=n,total=0,bad=0,minimal=0,maximum=0,systems=0,online=0,online_systems=0)
        for sent in range(1<<n):
            S=frozenset(c.BITS[sent])
            O=tuple(i for i in range(n) if i not in S)
            forms=c.frontier(n,sent)
            allowed=(None,)+tuple(frozenset(i for i,x in zip(S,mask) if x)
                      for mask in product((0,1),repeat=len(S)))
            def expand(row):
                return {i:S-frozenset(c.BITS[g]) for i,g in row}
            decoded=list(map(expand,forms))
            count=0
            evaluation={}
            for gs in product(allowed,repeat=len(O)):
                G={i:g for i,g in zip(O,gs) if g is not None}
                bad=sum(m for w,m in mass.items() if any(i not in w and g<=w for i,g in G.items()))>F(3,100)
                hits=sum(all(i in G and G[i]<=t for i,t in r.items()) for r in decoded)
                assert bad==bool(hits),(n,S,G,bad,hits)
                if G in decoded:assert hits==1
                stats['total']+=1
                count+=bad
                evaluation[gs]=bad
            stats['bad']+=count
            stats['minimal']+=len(forms)
            stats['maximum']=max(stats['maximum'],len(forms))
            stats['systems']=max(stats['systems'],b.count(forms))
            if n-1 in S:continue
            simple=b.incremental(n,sent)
            stats['online']=max(stats['online'],len(simple))
            stats['online_systems']=max(stats['online_systems'],b.count(simple))
            # Under a feasible past and passing singleton for the new omission,
            # exactly the surviving templates are needed to cover the bad cases.
            for gs,bad in evaluation.items():
                if not bad:continue
                if evaluation[gs[:-1]+(None,)]:continue
                G={i:g for i,g in zip(O,gs) if g is not None}
                for i,g in G.items():
                    earlier=frozenset(j for j in g if j<i)
                    critical=sum(m for w,m in mass.items() if i not in w and earlier<=w)>F(3,100)
                    if critical:break
                else:
                    assert any(all(i in G and G[i]<=u for i,u in expand(row).items()) for row in simple)
        rows.append(stats)
    final=rows[-1]
    assert (final['total'],final['bad'],final['minimal'],final['maximum'],final['systems'])==(30011,21730,756,21,97)
    assert [s['online_systems'] for s in rows]==[0,0,0,1,4,20]
    return rows

def roots():
    z=F(0)
    assert c.Root(F(1),F(2)).sign((-1,-2,1))==0
    assert c.Root(F(1),F(9,4)).sign((5,-2))==0
    assert c.Root(F(1),F(2)).below(c.Root(F(1),F(2)+F(1,2**277)))
    assert not c.Root(F(1),F(2)).below(c.Root(F(1),F(2)))
    assert not c.Root(F(1),F(1)).below(c.Root(F(-1),F(9)))
    # Exact common root sqrt(2). x^2<2 and x^4>4 have no intersection.
    assert c.interval(F(1),F(2),[(F(2),z,F(-1))],[(F(-4),z,z,z,F(1))]) is None
    assert c.interval(F(1),F(2),[(F(2),z,F(-1))],[(F(-4)+F(1,2**240),z,z,z,F(1))]) is not None
    assert c.interval(F(1),F(2),[(F(-2),F(3),F(-1))],[]) is not None
    assert c.interval(F(1),F(2),[(F(-1),F(2),F(-1))],[]) is None
    assert c.interval(F(1),F(1),[(F(0),F(1),F(-1))],[]) is None
    assert c.interval(F(1),F(1),[(F(1),F(1),F(-1))],[]) is not None
    return 10

def branch_data(advances):
    box=tuple(map(F,(8,8,'1.4','1.4',1,1)))
    p=F(73,10)
    y=tuple(p+F(11,3000)*a for a in advances)
    return box,p,y,tuple(F(2135+400*i,1000) for i in range(5))+(F(4045,1000),)

def examples():
    for path,cost in [((330,150,30,60,90,120),(2,4,4)),((330,150,300,180,210,240),(5,2,4))]:
        data=branch_data(path)
        c.check(data)
        assert tuple(b.schedule(data,k).bit_count() for k in (2,3,0))==cost
        for h in range(1,7):
            prefix=c.rational(data,h)
            for k in (2,3,0):
                assert b.schedule(prefix,k)==b.schedule(data,k)&((1<<h)-1)
    for eps in [-1,0,1]:
        data=c.rational(branch_data([20+F(eps,2**180)]),1)
        assert c.decide(data,0,validate=True)==b.may_skip(data,0,validate=True)==(eps<=0)
    return 2,3

def points(count):
    rng=Random(12300000161)
    workloads=0
    direct=0
    for t in range(count):
        n=t%6+1
        y=[rng.choice((-10,0,1,19,20,21,40,90,100,120,180,250,300,650,750,1100)) for _ in range(n)]
        case=c.rational(branch_data(y),n)
        d=F(rng.randrange(68,93),10)
        v=F(rng.randrange(130,161),100)
        a=F(rng.randrange(8,13),10)
        data=((d,d,v,v,a,a),*case[1:])
        _,p,targets,f=data
        states={0}
        for j in range(1,n+1):
            pre=c.rational(data,j)
            bit=1<<(j-1)
            nxt=set()
            for s in states:
                yes=c.direct(pre,s,(d,v,a))<=c.LIMIT
                on=b.may_skip(pre,s,validate=True)
                frame=c.decide(pre,s,validate=True)
                assert on==frame==yes,(pre,s,on,frame,yes)
                workloads+=1
                if yes:nxt.add(s)
                if targets[j-1]>p:nxt.add(s|bit)
            states=nxt
            s=sum(1<<k for k in range(j) if targets[k]>p and rng.randrange(2))
            assert c.decide(pre,s,validate=True)==(c.direct(pre,s,(d,v,a))<=c.LIMIT)
            direct+=1
    return dict(singleton=count,feasible_work=workloads,other_schedules=direct)

def selftest(count=192):
    return dict(roots=roots(),examples=examples(),discrete=logic(),points=points(count))

if __name__=='__main__':
    assert __debug__
    print('PASS exact decision',selftest())
