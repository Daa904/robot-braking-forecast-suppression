"""A43. Exact tariff and one-byte interface audits. No numerical libraries."""
from itertools import product
from fractions import Fraction as F
from math import prod,comb
from functools import lru_cache
from random import Random
from . import bitmap as b
from . import finite as c
from . import bounded as d

def cost_check():
    points=0
    for j in range(5):
        for u in (F(0),F(1,5),F(2,5),F(3,5),F(4,5),F(1)):
            a=F(14+j,20)+u/20
            trans=((1-(1-a)/19,(1-a)/19),(1-a,a))
            for w in range(64):
                target=F(1 if w&1 else 19,20)*prod(trans[w>>i&1][w>>(i+1)&1] for i in range(5))
                actual=sum(b.WEIGHTS[j*6+k][w]*comb(5,k)*u**k*(1-u)**(5-k) for k in range(6))
                assert actual==target*b.UNIT
                points+=1
    assert all(b.POINTS[0][j]*c.DEN==b.UNIT*c.MASS[j] for j in range(64))
    cnt=links=passed=0
    for s in range(64):
        omit=c.BITS[63^s]
        for terms in c.tuples_for(6,s):
            out=tuple((i,g) for i,g in zip(omit,terms) if g>=0)
            e=b.event(out)
            brute=sum(1<<w for w in range(64) if any(not(w>>i&1) and g&w==g for i,g in out))
            assert brute==e
            upper=b.tariff(e)
            assert (upper<=b.CAP)==(not c.fails(e))
            for j,(i,m) in enumerate(out):
                smaller=out[:j]+out[j+1:]
                assert b.charge(smaller)<=upper
                links+=1
                for k in c.BITS[s^m]:
                    updated=out[:j]+((i,m|1<<k),)+out[j+1:]
                    assert b.charge(updated)<=upper
                    links+=1
            cnt+=1
            passed+=int(upper<=b.CAP)
    assert cnt==30011
    return dict(exact_basis=points,roles=cnt,compared=links,pass_count=passed)

def entry(data):
    _,p,y,f=data
    act,guards=d.facts(data)
    rise=sum(1<<j for j,x in enumerate(y) if x>p)
    full=[sum(1<<l for l,m in enumerate(y) if m>p and not d.strict(data,i,m)) for i in range(len(y))]
    return rise,act,*full,*([0]*(6-len(y))),*guards,*([0]*(6-len(y)))

def encoder():
    # All source-side payload meanings, including previously rejected requests.
    plans=0
    levels=set()
    for t in range(6):
        for actual in range(1<<t):
            for payload in range(1<<t):
                for active in (0,1):
                    weak=[0]*6
                    timely=[0]*6
                    weak[t]=payload&actual
                    for k in c.BITS[payload&~actual]:timely[k]=1<<t
                    record=(63,active<<t,*weak,*timely)
                    message=b.request(record,t,actual)
                    assert message==64+(active<<5)+payload
                    levels.add(message)
                    plans+=1
    assert levels==set(range(64,128))
    return plans

def checks():
    rng=Random(13100000233)
    box=tuple(map(F,('8.72','9.08','1.3','1.42','.9','1.1')))
    f=tuple(F(282+50*i,125) for i in range(6))
    p=F('7.3')
    same=box,p,(F('7.60'),)*6,f
    q=entry(same)
    example={}
    for mode in b.MODES:
        sent,hist,usage=b.schedule([q]*119,[list(range(119)) for i in range(6)],119,mode)
        lost=sum(6-x.bit_count() for x in sent)
        assert lost<=19
        example[mode]=dict(omitted=lost,subtotals=[g-o for g,o,*_ in usage],
                 fees=[str(F(v[2],b.UNIT)) for v in usage])
    assert example['Fixed']['omitted']==2 and example['Last']['omitted']==7
    worked=probes=maps=choices=0
    for idx in range(48):
        m=1+idx%7
        n=1+idx%m
        entries=[]
        for j in range(m):
            y=tuple(F(rng.randrange(7200,7750),1000) for _ in range(6))
            row=entry((box,p,y,f))
            entries.append(row)
            for t in range(6):
                prev=entry((box,p,y[:t+1],f[:t+1]))
                for z in range(1<<t):
                    assert b.request(prev,t,z)==b.request(row,t,z)
                    probes+=1
        priority=[rng.sample(range(m),m) for _ in range(6)]
        accepted=[sorted([j for j in line if entries[j][0]>>i&1][:n]) for i,line in enumerate(priority)]
        for mode in b.MODES:
            sent,hist,usage=b.schedule(entries,priority,n,mode,accepted,True)
            assert all(v[2]<=b.CAP for v in usage)
            for j,s in enumerate(sent):
                for t in range(6):
                    assert not s>>t&1 or j in accepted[t]
            for t in range(6):
                maps+=1
                if mode=='Active' or mode=='Last' and t<5 or mode=='Wait4' and t<3:continue
                choices+=2**len(accepted[t])
                worked+=1
    return dict(example=example,encoder=encoder(),prefix=probes,bitmaps=maps,decisions=worked,subsets=choices)

def audit():
    assert __debug__
    return {**cost_check(),**checks()}

if __name__=='__main__':print(audit())
