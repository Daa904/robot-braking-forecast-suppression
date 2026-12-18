"""A36 upper bound. Integer weighted counts and exact event tests on entire parameter bands."""
from __future__ import annotations
from collections import Counter
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from . import law
from .domain import B,IDS,SIZE,SUB,FAIL,BAD,Scalar,descriptions

PAIRS=tuple(k for k in range(64) if SIZE[k]==2)
TRIPLES=tuple(k for k in range(64) if SIZE[k]==3)
# Label, lower endpoint, excluded upper endpoint, numerator, multiset of policies.
BANDS={
    'A':('u1','v0',21,{9:8,0:5}),
    'B':('v0','u2',8,{9:3,0:2}),
    'C':('u2','v1',12,{2:2,3:3,0:2}),
    'D':('v1','u3',5,{2:1,3:1,0:1}),
    'E':('u3','v2',22,{2:1,13:2,14:2,4:2,0:8}),
    'F':('v2','v3',19,{23:1,3:1,4:3,24:1,0:7}),
    'G':('v3','v4',16,{2:1,3:2,4:2,0:6}),
    'H':('v4','u4',10,{2:1,3:1,4:1,0:4})}
def reserve(tag,i,s,active,g,buy):
    """Current target must be active. No future bits enter a decision."""
    if tag==0:return False
    if tag==9:return SIZE[s]==1 and SIZE[active&(B[i]-1)]==1
    if tag==23:
        if i==1 and s==1:return True
        if i==2 and s in (1,2):return bool(buy&4)
        if i==2 and s==3 and buy&4 and g[1]&1 and g[2]&1 and not buy&64:return True
        return False
    if tag==24:return bool(i==3 and buy&8 and SIZE[s]==1 and buy&64)
    if tag in (13,14):
        if i==3 and active&15==15 and buy&78==78 and g[2]&3==3 and g[1]&1 and g[3]&5==1:
            if tag==13 and s==5:return True
            if tag==14:return False
        tag-=10
    return bool(i+1==tag and buy&B[i] and SIZE[s]==1)

def detailed(scalar,act,g,t,buy,compare,rule,budget):
    """Each successful omission must hold at every possible state.
    Each forced transmission must still have a state witnessing failure."""
    pool,needed=scalar.allowed(act,g,t,buy,compare)
    if not pool:return 0
    arms=tuple(rule)
    answer=0
    def visit(i,masks,available,needs):
        nonlocal answer
        if i==6:
            cost=sum(SIZE[s]*rule[u] for u,s in zip(arms,masks))
            answer=max(answer,cost)
            return
        b=B[i]
        if not b&act:
            visit(i+1,masks,available,needs)
            return
        remaining=SIZE[act&~(b-1)]
        if sum((SIZE[s]+remaining)*rule[u] for u,s in zip(arms,masks))<=budget:return
        pay=[reserve(u,i,m,act,g,buy) for u,m in zip(arms,masks)]
        tests=sorted(set(m for take,m in zip(pay,masks) if not take))
        def branch(index,send,states,witnesses):
            if index==len(tests):
                new=[m+b if (take or m in send) else m for m,take in zip(masks,pay)]
                visit(i+1,new,states,witnesses)
                return
            s=tests[index]
            neg=~scalar.lower[i+1][s]
            # Sending because it is compulsory cannot occur if a feasible
            # benchmark is already included in the current tentative mask.
            if t&(2*b-1)&~s and states&neg:
                branch(index+1,send|{s},states,witnesses+[neg])
            safe=states&scalar.upper[i+1][s]
            if safe and all(safe&z for z in witnesses):
                branch(index+1,send,safe,witnesses)
        branch(0,set(),available,needs)
    visit(0,[0]*len(arms),pool,needed)
    return answer

def test_instance(active,g,t,buy,rule,limit,force,allows,complete):
    # A tester with the complete strength matrix also knows potential
    # later protectors, but still does not assume they arrive in time.
    @lru_cache(None)
    def status(i,s):
        bit=B[i]
        omitted=active&(2*bit-1)&~s
        if force[g[i]&s][bit]:return -1
        if complete:
            for erased in SUB[s]:
                missing=0
                for l in IDS[omitted]:
                    if not g[l]&(s^erased):missing|=B[l]
                if force[erased][missing]:return -1
        bad=0
        for l in IDS[omitted]:
            cover=g[l]&s&(B[l]-1)
            if not cover:return 0
            bad|=BAD[l][cover]
        return 1 if allows(bad) else 0
    for i in IDS[active&~t]:
        if status(i,t&(B[i]-1))<0:return -1
    peaks=[]
    for arm in rule:
        histories=[0]
        for i in IDS[active]:
            b=B[i]
            nxt=[]
            for s in histories:
                if reserve(arm,i,s,active,g,buy):
                    nxt.append(s+b)
                    continue
                z=status(i,s)
                if z<0:nxt.append(s+b)
                else:
                    nxt.append(s)
                    if z==0 and t&(2*b-1)&~s:nxt.append(s+b)
            histories=nxt
        peaks.append(max(SIZE[s] for s in histories))
    return sum(v*w for v,w in zip(peaks,rule.values()))

def relax(scalar,book,mode,lo,hi,verbose=False):
    first,last,num,weights=BANDS[mode]
    small=mode in 'AB'
    compare=mode in 'EF'
    def lb(v):return F(v.lo,v.den)
    assert lb(law.root(first))<=lb(lo)<lb(hi)<=lb(law.root(last))
    scalar.interval(lo,hi)
    force=tuple(tuple(not law.fits(FAIL[bad]&~FAIL[other],hi,True) for other in range(64)) for bad in range(64))
    @lru_cache(None)
    def allowed(e):return law.fits(e,lo)
    metrics=Counter()
    errors=Counter()
    examples={}
    checked=set()
    for (act,prior,purchase),matrices in book.items():
        if small and act&7==7:continue
        buy=purchase if compare else purchase&15
        if not compare:
            # Do not drop a full matrix when merging the two numeric orders.
            mats=book.get((act,prior,buy^64),())
            key=act,prior,buy
            if key in checked:continue
            checked.add(key)
            matrices=tuple(set(book.get(key,())+mats))
        metrics['records']+=1
        for size in ((2,3) if small else (2,)):
            cap=num*size
            if SIZE[act]*sum(weights.values())<=cap:continue
            for t in PAIRS if size==2 else TRIPLES:
                if any(force[prior[i]&t][B[i]] for i in IDS[act&~t]):continue
                metrics['paired']+=1
                peak=test_instance(act,prior,t,buy,weights,cap,force,allowed,False)
                if peak<=cap:continue
                metrics['expand']+=1
                for g in matrices:
                    metrics['refine']+=1
                    peak=test_instance(act,g,t,buy,weights,cap,force,allowed,True)
                    if peak<=cap:continue
                    metrics['scalar']+=1
                    result=detailed(scalar,act,g,t,buy,compare,weights,cap)
                    if result>cap:
                        key=(t,act,result,cap)
                        errors[key]+=1
                        examples.setdefault(key,(g,buy))
    if verbose:
        print(mode,lo.name,hi.name,'failure',sum(errors.values()),dict(metrics),flush=True)
        for key,n in errors.most_common(4):print(key,n,examples[key],flush=True)
    return dict(mode=mode,lo=lo.name,hi=hi.name,stages=dict(metrics),open=sum(errors.values()))

def run():
    cli=ArgumentParser()
    cli.add_argument('ranges',nargs='+')
    opts=cli.parse_args()
    full=descriptions()
    q=Scalar()
    for arg in opts.ranges:
        key=arg.split(',')
        tag=key[0]
        x,y=key[1:] if len(key)>1 else BANDS[tag][:2]
        relax(q,full,tag,law.root(x),law.root(y),True)
if __name__=='__main__':run()
