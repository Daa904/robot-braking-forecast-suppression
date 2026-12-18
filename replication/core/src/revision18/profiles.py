"""A42. Necessary prefix events, exact grid upper bounds and interval sufficiency.
Pure Python. No material from any future transmission enters a sender.
"""
from __future__ import annotations
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from itertools import product,combinations_with_replacement
from math import comb,lcm,prod
from hashlib import sha256
from pathlib import Path
import argparse,json

P=F(1,20)
LOW,HIGH=F(7,10),F(19,20)
DELTA=F(3,100)
FIXED=(LOW,)
NEEDED=(LOW,F(3,4),F(4,5),F(17,20),F(9,10),HIGH)
SPEC='b1560dd3e25092d149a2acc0b093ecdc2a0d81f636499b496acac1572b6a72dc'
BASE=Path(__file__).resolve().parents[2]/'实验结果'/'车组上限42'

def q(t,omitted,a,p=P):
    positions=[i for i in range(t) if not omitted>>i&1]
    if not positions:return F(1)
    r=(a-p)/(1-p)
    return p*prod(p+(1-p)*r**(k-j) for j,k in zip(positions,positions[1:]))

def bill(t,s,a,p=P):
    return q(t,s,a,p)-p*a**(t-1)

def total(cost,kind):
    if kind=='any':return sum(cost,F(0))
    assert kind=='ind'
    return 1-prod(1-v for v in cost)

def word_check(t,a,p=P):
    r=p*(1-a)/(1-p)
    trans=((1-r,r),(1-a,a))
    mass={w:(p if w&1 else 1-p)*prod(trans[(w>>i)&1][(w>>(i+1))&1] for i in range(t-1))
          for w in range(1<<t)}
    assert sum(mass.values())==1
    for s in range(1<<t):
        mandatory=((1<<t)-1)^s
        event=sum(v for w,v in mass.items() if w&mandatory==mandatory and w!=((1<<t)-1))
        assert event==bill(t,s,a,p)
    return 1<<t

def single_limits(kind,robust):
    hits=[]
    for j in range(1,7):
        a=max(F(j-2,j-1),LOW) if j>=2 and robust else LOW
        unit=P*a**(j-2)*(1-a) if j>=2 else 1-P
        k=0
        while total([unit]*(k+1),kind)<=DELTA:k+=1
        hits.append(k)
    return tuple(hits)

def grid(t,alphas):
    # A feasible schedule must pass each of these point tests.
    result=[]
    for a in alphas:
        fees=[bill(t,s,a) for s in range(1<<t)]
        unit=lcm(DELTA.denominator,*(v.denominator for v in fees))
        result.append((tuple(int(v*unit) for v in fees),unit,int(DELTA*unit)))
    return result

def admissible(kind,shape,point_cost):
    if kind=='any':return all(sum(row[i] for i in shape)<=cap for row,unit,cap in point_cost)
    for row,unit,cap in point_cost:
        z=prod(unit-row[i] for i in shape)
        if z*unit<(unit-cap)*unit**len(shape):return False
    return True

def add_round(shape,bit,limit,size):
    types=sorted(Counter(shape).items())
    def extend(k,charged,left):
        if k==len(types):
            for n in range(min(left,size-len(shape))+1):
                yield tuple(sorted(charged+[bit]*n))
            return
        i,m=types[k]
        for h in range(min(left,m)+1):
            yield from extend(k+1,charged+[i]*(m-h)+[i|bit]*h,left-h)
    return extend(0,[],limit)

def enumerate_shapes(kind,robust,max_members=None,trace=False):
    # Preserve the actual association of omissions across time; sorting only
    # quotients out permutations of whole histories. Ignore unused members.
    caps=single_limits(kind,robust)
    bound=sum(caps) if max_members is None else max_members
    latest=[()]
    history=[]
    for t in range(2,7):
        points=grid(t,NEEDED if robust else FIXED)
        accepted=[]
        considered=0
        for shape in latest:
            for up in add_round(shape,1<<(t-1),caps[t-1],bound):
                considered+=1
                if admissible(kind,up,points):accepted.append(up)
        assert len(set(accepted))==len(accepted)
        history.append(dict(t=t,visits=considered,kept=len(accepted)))
        if trace:print(kind,robust,history[-1],flush=True)
        latest=accepted
    return latest,history

def multiply(a,b):
    ans=[F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):ans[i+j]+=u*v
    return ans

@lru_cache(None)
def bezier(t,s):
    # Power coefficients on [0,1] with alpha=.70+.25*x; cap p=.05.
    def power(b,e):
        z=[F(1)]
        for _ in range(e):z=multiply(z,b)
        return z
    positions=[i for i in range(t) if not s>>i&1]
    assert positions and positions[0]==0
    z=[P]
    for j,k in zip(positions,positions[1:]):
        v=power(((LOW-P)/(1-P),(HIGH-LOW)/(1-P)),k-j)
        v=[u*(1-P) for u in v]
        v[0]+=P
        z=multiply(z,v)
    w=power((LOW,HIGH-LOW),t-1)
    z+=[F(0)]*(t-len(z))
    coeff=[a-P*b for a,b in zip(z,w,strict=True)]
    out=tuple(sum(coeff[i]*F(comb(k,i),comb(t-1,i)) for i in range(k+1)) for k in range(t))
    for u in (F(0),F(1,3),F(1)):
        val=sum(v*comb(t-1,k)*u**k*(1-u)**(t-1-k) for k,v in enumerate(out))
        assert val==bill(t,s,LOW+u*(HIGH-LOW))
    return out

def halve(row):
    parts=[row]
    while len(row)>1:
        row=tuple((u+v)/2 for u,v in zip(row,row[1:]))
        parts.append(row)
    return tuple(q[0] for q in parts),tuple(q[-1] for q in reversed(parts))

def certify(shape,kind,robust):
    ends=[]
    for t in range(1,7):
        pre=tuple(s&((1<<t)-1) for s in shape)
        if not robust:
            q0=total([bill(t,s,LOW) for s in pre],kind)
            if q0>DELTA:return None
            ends.append(dict(t=t,leaves=1,depth=0,bound=q0))
            continue
        tasks=[(tuple(bezier(t,s) for s in pre),0)]
        high=F(0)
        leaves=md=0
        while tasks:
            polys,depth=tasks.pop()
            # These bounds need no information about the extrema of a product.
            upper=total([max(p) for p in polys],kind)
            if upper<=DELTA:
                high=max(high,upper)
                leaves+=1
                md=max(depth,md)
                continue
            if max(total([v[j] for v in polys],kind) for j in (0,-1))>DELTA:return None
            assert depth<40,(shape,t)
            pairs=[halve(v) for v in polys]
            tasks.extend((tuple(x[j] for x in pairs),depth+1) for j in (0,1))
        ends.append(dict(t=t,leaves=leaves,depth=md,bound=high))
    return ends

def score(group):
    return sum(z.bit_count() for z in group)

def brute(kind,robust,k,profiles):
    # Enumerate complete rows in a different order from the dynamic search.
    alt=[]
    m=[grid(t,NEEDED if robust else FIXED) for t in range(2,7)]
    for f in combinations_with_replacement(range(0,64,2),k):
        if all(admissible(kind,[v&((1<<t)-1) for v in f],m[t-2]) for t in range(2,7)):
            alt.append(tuple(v for v in f if v))
    assert set(alt)=={x for x in profiles if len(x)<=k}
    return len(alt)

def solve(kind,robust,trace=False):
    shapes,hist=enumerate_shapes(kind,robust,trace=trace)
    checks=brute(kind,robust,3,shapes)
    caps=single_limits(kind,robust)
    front=[]
    old=0
    for j in range(1,sum(caps)+1):
        here=max(score(x) for x in shapes if len(x)<=j)
        if here==old:continue
        for winners in sorted((x for x in shapes if len(x)<=j and score(x)==here),
                              key=lambda x:(sum(i.bit_count()**2 for i in x),x)):
            proof=certify(winners,kind,robust)
            if proof is not None:
                front.append(dict(links=j,score=here,masks=winners,certificate=proof))
                old=here
                break
        else:raise AssertionError((kind,robust,j,here,'grid bound requires refinement'))
    return dict(limits=caps,trials=hist,frontier=front,brute=checks)

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--trace',action='store_true')
    cli.add_argument('--create',action='store_true')
    cli.add_argument('--quick',action='store_true')
    arg=cli.parse_args()
    assert __debug__
    print('limits',[(k,a,single_limits(k,a)) for k in ('any','ind') for a in (False,True)])
    if arg.quick:solve('any',True,True)
    else:
        from . import joint_limit
        joint_limit.record(arg)
