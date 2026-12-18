"""The bounded prefix selector. No future erasures or state observations.
Can be run in the small reproduction bundle without Python solver packages.
"""
from __future__ import annotations
from collections import Counter
from . import finite as c,bounded as b

def key(entry):
    active=entry[1]
    full=entry[2:8]
    return tuple(full[j]&((1<<j)-1) if active>>j&1 else -1 for j in range(3))+(int(not active&2 or bool(full[1]&4)),)

def third(k):
    first,second,third,strong=k
    if first<0 or third<0 or not strong:return 0
    if (second,third)==(1,1):return 3
    if (second,third) in [(-1,1),(-1,3),(1,3)]:return 2
    return 0

def choose(entry,fetch,stats,minstats,validate=True):
    # fetch(n) supplies only the realized public input through opportunity n.
    rise,active=entry[:2]
    timed=entry[8:14]
    k=key(entry)
    cache={}
    def can(n,sent,counter):
        index=(n<<6)+sent
        if index in cache:return cache[index]
        counter['queries']+=1
        plan=b.code(n,sent,active,timed)
        if isinstance(plan,bool):
            counter['quick_pass' if plan else 'quick_fail']+=1
            ok=plan
        else:
            counter['joint_at_'+str(n)]+=1
            ok=b.finish(fetch(n),sent,plan,counter,validate)
        cache[index]=ok
        return ok
    costs=[]
    for branch in (0,2,3):
        sent=0
        for j in c.BITS[active]:
            if (j+1==branch and sent.bit_count()==1 and (branch==2 or k[-1])) or not can(j+1,sent,stats):
                sent|=1<<j
        costs.append(sent)
    assert not (costs[0]^costs[2])&3
    # Offline benchmark. An inactive rise may be sent voluntarily.
    valid=[0]
    mins=[]
    for j in range(6):
        bit=1<<j
        if rise&bit:
            new=[s|bit for s in valid]
            if active&bit:new.extend(s for s in valid if can(j+1,s,minstats))
            else:new.extend(valid)
            valid=new
        assert valid and all(v&((bit<<1)-1) in valid for v in costs)
        mins.append(min(s.bit_count() for s in valid))
    return tuple(costs),third(k),tuple(mins)
