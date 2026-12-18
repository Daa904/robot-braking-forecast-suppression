"""A41. Exact any-event mass with independent labels or a balanced permutation."""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import prod
from . import finite as c

WEIGHTS=(2,2,1,2)
D=c.DEN
FULL=(1<<64)-1

def mask_values(x,y,z,h):
    return (x,y if h>=2 else z,y if h==3 else z,z)

def weighted(x):
    return 2*x[0]+2*x[1]+x[2]+2*x[3]

@lru_cache(16384)
def mass(mask):
    return sum(p for w,p in enumerate(c.MASS) if (mask>>w)&1)

def without(n,vectors):
    """Expected product of successes with nonconstant rows from a stratum.

    A row gives four integer success masses. The common denominator for
    those masses is external to this function. 'n' includes constant rows.
    """
    assert n>=len(vectors)
    if not vectors:return 1,1
    if len(vectors)==1:return weighted(vectors[0]),7
    r=(n+6)//7
    stock=tuple(v*r for v in WEIGHTS)
    # Identical members can be dropped. Rows are exchangeable before drawing.
    states={stock:1}
    den=1
    for k,row in enumerate(vectors):
        out={}
        for s,p in states.items():
            for j,v in enumerate(row):
                if not v or not s[j]:continue
                nxt=s[:j]+(s[j]-1,)+s[j+1:]
                out[nxt]=out.get(nxt,0)+p*s[j]*v
        if not out:return 0,1
        states=out
        den*=7*r-k
    return sum(states.values()),den

def deterministic(masks):
    # Known schedule. Treat words on different links as independent or identical.
    tally=0
    success=1
    den=1
    union=0
    for s in masks:
        if s:
            m=mass(s)
            tally+=m
            success*=D-m
            den*=D
            union|=s
    return tally,F(den-success,den),F(mass(union),D)

def aggregate(patterns,keys):
    """patterns in H2,H3,H,h order. Return marginal mass and four group risks."""
    members=[0]*4
    total=0
    # Common-word comparison can immediately settle deterministic words.
    guaranteed=possible=0
    flexible=[]
    unequal=[[] for _ in members]
    iid=base=den=1
    for (x,y,z,h),g in zip(patterns,keys,strict=True):
        members[g]+=1
        if x==z and (not h or y==z):
            guaranteed|=x
            possible|=x
            if not x:continue
            total+=7*mass(x)
            base*=D-mass(x)
            den*=D
            continue
        row=mask_values(x,y,z,h)
        guaranteed|=x&z&(y if h else FULL)
        possible|=x|z|(y if h else 0)
        flexible.append((g,row))
        val=tuple(D-mass(u) for u in row)
        total+=7*D-weighted(val)
        if min(val)==max(val):
            base*=val[0]
        else:
            unequal[g].append(val)
            iid*=weighted(val)
        den*=D
    n=sum(map(len,unequal))
    v,w=base*iid,den*7**n
    independent=F(w-v,w)
    v,w=base,den
    for size,entries in zip(members,unequal):
        num,z=without(size,entries)
        v*=num
        w*=z
    layered=F(w-v,w)
    shared=common=F(mass(guaranteed),D)
    left=possible^guaranteed
    while left:
        bit=left&-left
        left-=bit
        entries=[[] for _ in members]
        prod7=1
        scale=1
        for g,row in flexible:
            if not any(y&bit for y in row):continue
            q=tuple(int(not(y&bit)) for y in row)
            assert sum(q)>0
            entries[g].append(q)
            prod7*=weighted(q)
            scale*=7
        v=w=1
        for size,part in zip(members,entries):
            num,z=without(size,part)
            v*=num
            w*=z
        m=c.MASS[bit.bit_length()-1]
        shared+=F(m*(scale-prod7),D*scale)
        common+=F(m*(w-v),D*w)
    res=(independent,layered,shared,common)
    assert all(0<=z<=1 and z<=F(total,7*D) for z in res)
    return total,*res

def direct(rows):
    """Exhaustive check on one small stratum, same performance-independent input."""
    assert len(rows)<=7
    avgi=avgs=F(0)
    tags=(0,0,1,1,2,3,3)
    k=0
    for draw in permutations(range(7),len(rows)):
        masks=[mask_values(*r)[tags[t]] for r,t in zip(rows,draw)]
        sent,a,b=deterministic(masks)
        avgi+=a
        avgs+=b
        k+=1
    r=aggregate(rows,[0]*len(rows))
    assert avgi/k==r[2] and avgs/k==r[4]
    return k

def audit():
    rows=[(c.BAD[i][1<<((i+1)%6)],c.BAD[i][1<<((i+2)%6)],c.BAD[i][1<<((i+3)%6)],(0,2,3)[i%3]) for i in range(6)]
    rows.append((0,0,0,0))
    checks=sum(direct(rows[:k]) for k in range(1,8))
    assert checks==13699
    # A second construction with replacement computed directly over all tags.
    from itertools import product
    a,b=F(0),F(0)
    for tags in product((0,0,1,1,2,3,3),repeat=4):
        masks=[mask_values(*row)[t] for row,t in zip(rows,tags)]
        _,x,y=deterministic(masks)
        a+=x
        b+=y
    p=aggregate(rows[:4],[0,1,0,1])
    assert p[1]==a/7**4 and p[3]==b/7**4
    assert aggregate([(0,0,0,0)]*9,[0]*9)==(0,0,0,0,0)
    assert aggregate([(FULL,0,0,3)]*7,[2]*7)==(14*D,F(1)-F(5,7)**7,1,F(1)-F(5,7)**7,1)
    return dict(balanced=checks,independent=7**4,extremes=2)

if __name__=='__main__':
    assert __debug__
    print('PASS',audit())
