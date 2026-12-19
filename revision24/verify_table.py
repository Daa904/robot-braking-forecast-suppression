"""Recompute the six-slot count certificate in Table I using the Python standard library.
Uses one-based sets and complete binary decision strings. No simulator or data required.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, combinations
from functools import lru_cache
import sys, json

J=tuple(range(1,7))
all_slots=frozenset(J)
pairs=tuple(map(frozenset,combinations(J,2)))
def subsets(s):
    for n in reversed(range(len(s)+1)):
        for v in combinations(sorted(s),n):
            yield frozenset(v)
def records():
    """Recursive generation of the cutoffs. A bit mask records the earlier targets that pass."""
    unique=set()
    total=0
    for order in permutations(J):
        rank=dict(zip(order,J))
        def visit(i,masks,upper,reverse):
            nonlocal total
            if i==7:
                total+=1
                unique.add((masks,reverse))
                return
            for k in range(1+min(upper[rank[i]],rank[i])):
                revised=list(upper)
                for r in range(1,rank[i]):
                    revised[r]=min(revised[r],k)
                slots=-1 if k==0 else sum(2**(t-1) for t in order[k-1:] if t<i)
                visit(i+1,masks+(slots,),revised,rank[3]>=k if i==2 else reverse)
        visit(1,(),[6]*7,None)
    return total,sorted(unique)
def elementary():
    p,a=F(1,20),F(7,10)
    r=lambda j:p+(1-p)*((a-p)/(1-p))**j
    assert p*(1-r(3))>F(3,100)
    assert p*(1-a*r(2))==F(621,19000)>F(3,100)
    assert p*(1-a**2)<=F(3,100) and 2*p*(1-a)==F(3,100)
    assert 5*a**4>1 and p*(a-a**5)<F(27,1000)
    assert p*(1-a+F(1,4))==F(11,400)
    # The local box in Fig. 1. Units are seconds and SI.
    d,v,b,u=F('7.82'),F('1.46'),F('.9'),F('.3')
    y2=F('7.3')+F(11,3)*F('.15')
    t=(d-u*y2-((v-u)**2+u*u)/(2*b))/(v-u)
    assert d/v-v/(2*b)>t==F(42007,10440)>F('3.025')
    # Compute the optimum fixed mixture for the reported calibration budget.
    q=F(71,173)
    x,y=q*F(2,7),q*F(3,7)
    assert x==F(142,1211) and y==F(213,1211)
    assert x*60669+y*60721+(1-x-y)*60285==F(422847,7)
    assert max(2-x,2+x/2-y,1+x+y)==2-x==F(2280,1211)
    assert x*(60669-60285)+y*(60721-60285)==F(422847,7)-60285
def solve():
    elementary()
    total,recs=records()
    assert (total,len(recs))==(1087545,18515)
    cnt=Counter()
    for code,reverse in recs:
        active=frozenset(i for i,v in zip(J,code) if v!=-1)
        if len(active)<4:continue
        protect={i:frozenset(j for j in range(1,i) if code[i-1]//2**(j-1)%2) for i in active}
        def required(i,S):
            eligible=protect[i]&S
            return len(eligible)<2 and not eligible.intersection((i-1,i-2))
        comparators=[T for T in pairs if not any(required(i,T) for i in active-T)]
        if not comparators:continue
        h=0
        if reverse and {1,3}<=active:
            h={(1,1):3,(-1,1):2,(-1,3):2,(1,3):2}.get(code[1:3],0)
        @lru_cache(None)
        def certified(i,S):
            missing=(active-S)&frozenset(range(1,i+1))
            if not missing:return True
            gs={k:(S&protect[k]) for k in missing}
            if all(len(g)>=2 for g in gs.values()):return True
            if any(all(k-j<=2 and j in gs[k] for k in missing) for j in S):return True
            if len(missing)<3 and all(k-1 in gs[k] for k in missing):return True
            if min(missing)>=4 and all(({3} if k==4 else {1,3})<=gs[k] for k in missing):return True
            return False
        # A complete branch history is possible only if each of its decisions
        # survives all elementary implications. Inspect histories in decreasing cost.
        def valid(S,T,extra):
            for i in sorted(active):
                seen=frozenset(j for j in S if j<i)
                mandatory=(extra==i and len(seen)==1 and (i==2 or reverse)) or required(i,seen)
                if i not in S:
                    if mandatory:return False
                elif not mandatory and (all(t in seen for t in T if t<=i) or certified(i,seen)):
                    return False
            return True
        all_candidates=list(subsets(active))
        for T in comparators:
            v=tuple(next(len(S) for S in all_candidates if valid(S,T,branch)) for branch in (2,3,0))
            X,Y,Z=v
            assert Z<=4 and 2*X+3*Y+2*Z<=24 and 2*X+h*Y+(5-h)*Z<=24
            cnt[(h,)+v]+=1
    assert sum(cnt.values())==12395
    for h,num in [(0,10002),(2,1864),(3,529)]:
        triples=[t[1:] for t in cnt if t[0]==h]
        front=sorted(v for v in triples if not any(u!=v and all(x>=y for x,y in zip(u,v)) for u in triples))
        assert sum(cnt[(h,)+v] for v in triples)==num
        top=[max(2*x+j*y+(5-j)*z for x,y,z in triples) for j in (3,h)]
        assert top==[24,24]
        print('h',h,'pairs',num,'maxima',top,'frontier',front)
    return [list(v)+[n] for v,n in sorted(cnt.items())]
if __name__=='__main__':
    assert __debug__,'Run without -O'
    hist=solve()
    if len(sys.argv)==2:
        with open(sys.argv[1],encoding='utf8') as f:assert hist==json.load(f)['histogram']
        print('Full histogram matches the independent prefix-state recursion.')
    print('PASS 1,087,545 rank descriptions, 18,515 merged records, 12,395 pairs and calibrated F.')
