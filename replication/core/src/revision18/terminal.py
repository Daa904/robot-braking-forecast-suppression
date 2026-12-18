"""A53. Final-slot selection at a fixed count. All scores are integers.
Rows = (risk increment, source id, active, nominally quiet).
"""
from __future__ import annotations
from itertools import combinations,groupby,accumulate
from random import Random

VARIANTS=('Base','Tie-C','Quota-C','Tie-K','Quota-K','Tie-S','Quota-S')

def shuffle(items,ticket):
    groups={}
    for d,j,a,q in items:groups.setdefault((d,a),[]).append((j,q))
    result=[]
    for (d,a),part in groups.items():
        tags=[q for j,q in sorted(part,key=lambda p:(ticket[p[0]],p[0]))]
        for (j,_),v in zip(sorted(part),tags,strict=True):result.append((d,j,a,v))
    return result

def choose(items,cap,kind):
    base=sorted(items)
    spent=0
    k=0
    for d,j,a,q in base:
        if spent+d>cap:break
        spent+=d
        k+=1
    if kind=='Base':picked=base[:k]
    elif kind=='Tie':
        picked=sorted(items,key=lambda z:(z[0],not z[3],z[1]))[:k]
    else:
        assert kind=='Quota'
        low=[p for p in base if p[3]]
        high=[p for p in base if not p[3]]
        u=list(accumulate((d for d,*_ in low),initial=0))
        v=list(accumulate((d for d,*_ in high),initial=0))
        for n in range(min(k,len(low)),max(-1,k-len(high)-1),-1):
            if u[n]+v[k-n]<=cap:
                picked=low[:n]+high[:k-n]
                break
        else:raise AssertionError('base was feasible')
    bill=sum(p[0] for p in picked)
    high=sum(not z[3] for z in picked)
    nominal=sum(z[0] for z in picked if not z[3])
    assert len(picked)==k and spent<=bill<=cap
    if kind!='Quota':assert spent==bill
    return {p[1] for p in picked},bill,high,nominal

def audit():
    rng=Random(14900000437)
    count=comps=moving=0
    for n in range(11):
        for j in range(72):
            x=[(rng.randrange(9),i,rng.randrange(2),rng.randrange(2)) for i in range(n)]
            y=shuffle(x,[rng.random() for _ in x])
            cap=rng.randrange(24)
            allsets=[]
            for k in range(n+1):
                for subset in combinations(x,k):
                    count+=1
                    a=sum(z[0] for z in subset)
                    if a<=cap:allsets.append((k,a,sum(not z[3] for z in subset),sum(z[0] for z in subset if not z[3])))
            k=max(z[0] for z in allsets)
            matching=[s for s in allsets if s[0]==k]
            for mode in ('Base','Tie','Quota'):
                picked,b,h,m=choose(x,cap,mode)
                assert len(picked)==k
                if mode=='Tie':
                    best=min(z[1:] for z in matching)
                    assert (b,h,m)==best
                if mode=='Quota':
                    assert (h,b)==min((z[2],z[1]) for z in matching)
                    assert m==min(z[3] for z in matching)
                other=choose(y,cap,mode)
                if mode!='Base':assert (b,h,m)==other[1:]
                moving+=int(picked!=other[0])
                comps+=1
    return dict(subsets=count,checks=comps,changed=moving)
if __name__=='__main__':print('PASS',audit())
