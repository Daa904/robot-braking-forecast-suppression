"""Independent representation checks for the six-slot randomized count certificate."""
from itertools import product,permutations
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json,sys
import numpy as np
from . import law,domain,proof,verify

def rank_codes():
    # Independent, flat enumeration. Cuts are indexed by the rank itself.
    base=np.array(list(product(*(range(j+1) for j in range(1,7)))),dtype=np.int16)
    codes=[]
    count=0
    for perm in permutations(range(1,7)):
        v=base[:,np.array(perm)-1]
        legal=np.ones(len(v),dtype=bool)
        for j,r in enumerate(perm):
            for i,s in enumerate(perm):
                if j<i and r>s:legal&=v[:,j]>=v[:,i]
        count+=int(legal.sum())
        a=v[legal&((v>0).sum(axis=1)>=3)]
        code=np.full(len(a),int(perm[1]>perm[2]),dtype=np.uint64)
        for j in range(6):
            z=(np.array(perm)[None,:]>=a[:,j,None])&(a[:,j,None]>0)
            mask=(z*(1<<np.arange(6))).sum(axis=1,dtype=np.uint64)
            code=64*code+mask
        codes.append(code)
    expected=np.unique(np.concatenate(codes))
    book=domain.descriptions()
    result=set()
    for (active,prior,buy),rows in book.items():
        for full in rows:
            assert tuple(t&(2**j-1) for j,t in enumerate(full))==prior
            assert active==sum(1<<i for i,h in enumerate(full) if h)
            assert bool(buy&4)==(not full[1] or bool(full[1]&4))
            assert bool(buy&8)==all(not full[i] or full[i]&8 for i in (1,2))
            v=int(buy>=64)
            for z in full:v=64*v+z
            result.add(v)
    assert np.array_equal(np.array(sorted(result),dtype=np.uint64),expected)
    assert count==1087545
    return dict(raw=count,full=len(expected),codes=sha256(expected.tobytes()).hexdigest())

def exact_coords(n):
    """A second construction maintains actual dyadic coordinates.
    It checks the rank tables against realizable action lists."""
    def visit(x=(0,)):
        if len(x)==n+1:
            yield x[1:]
            return
        # Every new upper endpoint separates a different number of earlier values.
        previous=sum(x[-1]>q+64 for q in x)
        for i in range(previous,len(x)+1):
            l=x[-1] if i==0 else max(x[-1],x[i-1]+64)
            u=x[i]+64 if i<len(x) else l+128
            if l>=u:continue
            assert (l+u)%2==0
            a=(l+u)//2
            assert a>x[-1] and sum(a>v+64 for v in x)==i
            yield from visit(x+(a,))
    arr=np.asarray(list(visit()),dtype=np.int16)
    x=arr[:,np.array(list(permutations(range(n))))].reshape(-1,n)
    key=np.zeros(len(x),np.uint64)
    for j in range(n):
        values=(x>=x[:,j,None]-64)
        codes=(values*(2**np.arange(n))).sum(1,dtype=np.uint64)
        key=128*key+np.where(x[:,j]>64,codes,64).astype(np.uint64)
    unique,index=np.unique(key,return_index=True)
    assert np.array_equal(unique,domain.types(n))
    return x[index]

def actions():
    graph,events,raw=domain.event_tables()
    lookup=np.asarray(events,dtype=np.uint64)
    cnt=0
    seen=set()
    for n,(_,idx) in enumerate(graph,1):
        scores=exact_coords(n)
        words=np.arange(64)
        cut=(1<<n)-1
        for first in range(0,len(scores),1536):
            x=scores[first:first+1536]
            # Max executed advance in each surviving set, not a guard test.
            best=np.zeros((len(x),1<<n),np.int16)
            for s in range(1,1<<n):
                bit=s&-s
                best[:,s]=np.maximum(x[:,bit.bit_length()-1],best[:,s-bit])
            ref=best[:,cut&~words]
            for s in range(1<<n):
                bad=ref>best[:,s&~words]+64
                packed=np.packbits(bad,axis=1,bitorder='little').copy().view('<u8').ravel()
                comparison=lookup[idx[first:first+len(x),s]]
                assert np.array_equal(packed,comparison)
                cnt+=bad.size
                seen.update(map(int,np.unique(packed)))
    assert seen==set(events)
    return dict(executed_comparisons=cnt,events=len(seen)),events

def mass_at(num,den):
    # Common denominator 20*(19*den)^5. Zero bit is a delivery.
    b=den-num
    out=[]
    for w in range(64):
        path=tuple(int(t) for t in f'{w:06b}'[::-1])
        value=1 if path[0] else 19
        for prev,nxt in zip(path,path[1:]):
            fail=19*num if prev else b
            value*=fail if nxt else 19*den-fail
        out.append(value)
    scale=20*(19*den)**5
    assert sum(out)==scale
    return out,scale

def compare_risks(events):
    for x in range(6):
        vals,den=mass_at(x,5)
        for p,z in zip(law.MASS,vals,strict=True):
            assert z*law.DEN*5**(len(p)-1)==den*law.evaluate(p,x,5)
    names=[q.name for q in law.ROOTS]+['.455']
    tests=0
    equality=[]
    refs=[tuple(i for i in range(64) if w>>i&1) for w in events]
    for tag in names:
        point=law.root(tag)
        # Evaluate exact probabilities at tiny rational offsets using raw
        # paths. Include equality and approach from the left separately.
        if point.lo==point.hi:
            a=(point.lo*(1<<85)-1,point.den*(1<<85))
            b=point.lo,point.den
        else:
            a=point.lo,point.den
            b=point.hi,point.den
        wa,da=mass_at(*a);wb,db=mass_at(*b)
        eq=0
        for e,idx in zip(events,refs,strict=True):
            atleft=100*sum(wa[k] for k in idx)<=3*da
            atright=100*sum(wb[k] for k in idx)<=3*db
            assert atleft==law.fits(e,point,True)
            assert atright==law.fits(e,point)
            eq+=int(atleft!=atright)
            tests+=2
        equality.append(dict(name=tag,changed=eq))
    return dict(identities=384,direct=tests,thresholds=equality)

def check_causality():
    # The visible portion uniquely determines the reserve decision.
    seen={}
    totals=0
    for (act,g,buy),_ in domain.descriptions().items():
        for i in domain.IDS[act]:
            bit=1<<i
            cert=buy&(0 if i<2 else (68 if i==2 else 76))
            info=(i,act&(bit*2-1),g[:i+1],cert)
            if info in seen:continue
            for tag in (0,2,3,4,9,13,14,23,24):
                for sent in domain.SUB[act&(bit-1)]:
                    before=verify.reserve(tag,i,sent,act,g,buy)
                    # Replace every unavailable bit by its opposite.
                    mask=bit*2-1
                    new=tuple(z if k<=i else 63^z for k,z in enumerate(g))
                    after=verify.reserve(tag,i,sent,act^(63^mask),new,buy^((76 if i<2 else (8 if i==2 else 0))))
                    assert bool(before)==bool(after)
                    totals+=1
            seen[info]=1
    return dict(replaced=totals,infos=len(seen))

if __name__=='__main__':
    from argparse import ArgumentParser
    p=ArgumentParser()
    p.add_argument('--create',action='store_true')
    p.add_argument('--local',type=Path,default=proof.OUT)
    opt=p.parse_args()
    assert __debug__
    a=rank_codes()
    print('PASS alternative rank enumeration',a,flush=True)
    b,events=actions()
    print('PASS direct maximum at every loss word',b,flush=True)
    c=compare_risks(events)
    print('PASS raw probability probes',c,flush=True)
    d=check_causality()
    print('PASS reserve tests',d,flush=True)
    proof.save(opt.local/'independent.json',dict(ranks=a,actions=b,risk=c,prefix=d,program=proof.digest(Path(__file__))),opt.create)
