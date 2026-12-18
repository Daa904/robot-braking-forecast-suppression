"""A39. Bounded incremental predicate on a previously feasible prefix only."""
from __future__ import annotations
from itertools import product
from functools import lru_cache
from math import prod
from . import finite as c
from .finite import F,U,X,T,BITS

@lru_cache(None)
def incremental(n,sent):
    # A violating subevent that uses no new omission would already have
    # exceeded the cap before the current slot. A single unsafe subevent on
    # the earlier slots of an old omission is also impossible by feasibility.
    # For the new omission this last condition is checked by a scalar gate.
    assert not sent>>(n-1)
    return tuple(r for r in c.frontier(n,sent)
        if r[-1][0]==n-1 and all(not c.fails(c.BAD[i][(sent^g)&((1<<i)-1)]) for i,g in r))

def count(rows):
    return sum(prod(1+(g>>(i+1)).bit_count() for i,g in r) for r in rows)

def strict(data,i,m):
    (dl,dh,vl,vh,bl,bh),p,y,f=data
    top=min(vh,U+U*(y[i]-m)/T)
    w=vl-U
    if y[i]-m<=w*T/U:return False
    L=w*(f[i]+T)+U*m+(w*w+U*U)/(2*bh)
    C=top*(y[i]-(top-U)*T/U)-top*(top-2*U)/(2*bh)
    return L<dh and C>dl

def facts(data):
    c.check(data)
    (dl,dh,vl,vh,bl,bh),p,y,f=data
    active=0
    guards=[]
    w=vh-U
    for i in range(len(y)):
        g=0
        if strict(data,i,p):
            active|=1<<i
            for j in range(len(y)):
                if y[j]<=p or strict(data,i,y[j]):continue
                last=f[j]+X
                if last<=f[i]+T or w*(last-T)+U*y[i]+(w*w+U*U)/(2*bl)<=dl:g|=1<<j
        guards.append(g)
    return active,tuple(guards)

def code(n,sent,active,guards):
    # Returns an exact verdict or a tuple of remaining patterns.
    assert 1<=n<=6 and not sent>>(n-1)
    i=n-1
    if not active>>i&1:return True
    if c.fails(c.BAD[i][sent&guards[i]]):return False
    todo=tuple(r for r in incremental(n,sent)
               if all(active>>j&1 and not(guards[j]&g) for j,g in r))
    return todo or True

def finish(data,sent,todo,counts=None,validate=False):
    if isinstance(todo,bool):return todo
    c.check(data)
    tests=0
    def report(ok):
        assert tests<=20
        if counts is not None:
            counts['joint']+=1
            counts['joint_yes' if ok else 'joint_no']+=1
            counts['patterns']+=len(todo)
            counts['conjunctions']+=tests
            counts['peak']=max(counts['peak'],tests)
        return ok
    for row in todo:
        for choice in product(*(c.alternatives(data,i,g) for i,g in row)):
            tests+=1
            cert=c.geometry(data,choice)
            if cert is not None:
                if validate:
                    state=c.witness(data,cert)
                    assert c.direct(data,sent,state)>c.LIMIT
                return report(False)
    return report(True)

def may_skip(data,sent,counts=None,validate=False):
    """Require all past truncations feasible; sent is the actual previous mask."""
    n=len(data[2])
    return finish(data,sent,code(n,sent,*facts(data)),counts,validate)

def schedule(raw,branch):
    # Causal, no realized delivery or hidden state is used.
    assert branch in (0,2,3)
    n=len(raw[2])
    sent=0
    for k in range(1,n+1):
        data=c.rational(raw,k)
        active,guards=facts(data)
        if not active>>(k-1):continue
        buy=(k==branch and sent.bit_count()==1
             and (k==2 or not strict(data,1,data[2][2])))
        if buy or not finish(data,sent,code(k,sent,active,guards)):sent|=1<<(k-1)
    return sent
