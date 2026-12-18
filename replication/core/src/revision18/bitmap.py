"""A43. Online scheduler on one byte per source per decision, no delivery ACK.
Time is indexed from zero. Bits 0..4 describe earlier opportunities.
The central rule never reads a state, target, future slot or erasure.
"""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from .finite import BITS,BAD

RISE,ACTIVE=64,32
UNIT=20*380**5*10
CAP=3*UNIT//100
MODES=('Active','Fixed','Update','Wait4','Last')
assert CAP*100==3*UNIT and 512*UNIT<2**63

def edge(a,x,y):
    # a/20 is the persistence, p=1/20. Each conditional mass is scaled by 380.
    previous=19*a if x else 20-a
    return previous if y else 380-previous

def coefficients():
    values=[]
    for low in range(14,19):
        column=[[] for _ in range(6)]
        for w in range(64):
            v=[1 if w&1 else 19]
            for j in range(5):
                x,y=w>>j&1,w>>(j+1)&1
                z=[0]*(len(v)+1)
                for k,c in enumerate(v):
                    z[k]+=c*edge(low,x,y)
                    z[k+1]+=c*edge(low+1,x,y)
                v=z
            for i,a in enumerate(v):column[i].append(a*(10//comb(5,i)))
        values.extend(tuple(r) for r in column)
    assert all(sum(r)==UNIT and min(r)>0 for r in values)
    return tuple(values)

WEIGHTS=coefficients()
POINTS=tuple(WEIGHTS[i] for i in [0,5,11,17,23,29])

@lru_cache(None)
def tariff(wordset):
    if not wordset:return 0
    if wordset&1:return UNIT
    used=[k for k in range(64) if wordset>>k&1]
    return max(sum(r[k] for k in used) for r in WEIGHTS)

@lru_cache(None)
def event(history):
    mask=0
    for i,guard in history:mask|=BAD[i][guard]
    return mask

def charge(history):
    return tariff(event(history))

def request(entry,t,actual):
    """Local encoder. Uses only previous/current columns of the comparison tables."""
    assert actual>>t==0
    bit=1<<t
    if not entry[0]&bit:return 0
    code=RISE+(ACTIVE if entry[1]&bit else 0)
    code|=actual&entry[2+t]
    for i in BITS[((1<<t)-1)^actual]:
        if entry[8+i]&bit:code|=1<<i
    assert 0<=code<128 and not (code&31)>>t
    return code

@lru_cache(65536)
def alternatives(t,code,actual,history,fixed):
    assert code&RISE and not actual>>t and not (code&31)>>t
    cover=code&actual
    silent=history+((t,cover),) if code&ACTIVE else history
    send=history if fixed else tuple((k,z|(1<<t) if code>>k&1 else z) for k,z in history)
    u,v=charge(send),charge(silent)
    assert u<=charge(history)<=v and not (event(send)&~event(history))
    return send,silent,u,v

def choose(t,eligible,messages,actual,histories,mode,probe=False):
    """Inputs are controls alone. Unadmitted links stay unchanged."""
    assert mode in MODES
    forced=(mode=='Active' or (mode=='Wait4' and t<3) or (mode=='Last' and t<5))
    prev=sum(charge(h) for h in histories.values())
    assert prev<=CAP
    if forced:
        assert prev==0 and not histories
        return [j for j in eligible if messages[j]&ACTIVE],0,0,0,0
    base=prev
    choices=[]
    for j in eligible:
        history=histories.get(j,())
        send,silent,cost1,cost0=alternatives(t,messages[j],actual[j],history,mode=='Fixed')
        base+=cost1-charge(history)
        choices.append((cost0-cost1,j,send,silent))
    assert 0<=base<=prev
    cost=base
    omit=set()
    for premium,j,*_ in sorted(choices):
        if cost+premium>CAP:break
        omit.add(j)
        cost+=premium
    if probe and len(choices)<=10:
        valid=[sum(z) for z in product((0,1),repeat=len(choices))
               if base+sum(b*p[0] for b,p in zip(z,choices))<=CAP]
        assert max(valid)==len(omit)
    issued=[]
    returned=0
    rescued=0
    inactive=0
    for premium,j,send,silent in choices:
        if j in omit:new=silent
        else:
            issued.append(j)
            new=send
            rebate=charge(histories.get(j,()))-charge(send)
            returned+=rebate
            rescued+=int(rebate>0)
            inactive+=int(not(messages[j]&ACTIVE))
        if new:histories[j]=new
    assert cost==sum(charge(h) for h in histories.values())<=CAP
    return issued,cost,returned,rescued,inactive

def schedule(records,order,slots,mode,expected=None,probe=False):
    # One final grant bitmap per round. A sender observes its own earlier
    # grant bits. The controller reconstructs the shadow admission locally.
    m=len(records)
    actual=[0]*m
    histories={}
    seen=[0]*m
    usage=[]
    for t in range(6):
        messages=[request(rec,t,tag) for rec,tag in zip(records,actual)]
        if probe:
            assert all(not (code&31)>>t for code in messages)
        eligible=[j for j in order[t] if messages[j]&RISE][:slots]
        if expected is not None:assert sorted(eligible)==expected[t]
        for j in eligible:seen[j]|=1<<t
        issued,risk,refund,rescued,inactive=choose(t,eligible,messages,actual,histories,mode,probe)
        for j in issued:actual[j]|=1<<t
        usage.append((len(eligible),len(issued),risk,refund,rescued,inactive))
        if probe:
            for j,h in histories.items():
                assert all(i<=t and not actual[j]>>i&1 and seen[j]>>i&1 and g&~actual[j]==0 for i,g in h)
    assert all(not u&~v for u,v in zip(actual,seen))
    return actual,histories,usage
