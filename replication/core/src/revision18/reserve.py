"""A44. Seven-bit grant interface of A43, with two prior budget rules."""
from fractions import Fraction as F
from . import bitmap as b
from . import check_map as check

MODES=('Update','Last','Reserve','Price4')
R=b.UNIT*64//15625
assert F(R,b.UNIT)==F(64,15625) and b.CAP//R==7 and b.CAP%4==0

def selection(mode,t,base,options):
    # options = sorted tuples (extra tariff, id, active indicator).
    # Do not count automatically suppressed inactive requests as active skips.
    limit=b.CAP-base
    assert t<5 and mode in MODES[2:] and limit>=0
    best=total=active=0
    for k,(z,j,a) in enumerate(options,1):
        total+=z
        active+=a
        if total>limit:break
        if mode=='Price4':
            if 4*z>b.CAP:break
            best=k
        elif active+(limit-total)//R>=limit//R:best=k
    return best

def step(t,eligible,messages,actual,histories,mode,probe=False):
    assert mode in MODES
    if mode in MODES[:2] or t==5:
        return b.choose(t,eligible,messages,actual,histories,mode if mode in MODES[:2] else 'Update',probe)
    prev=sum(b.charge(h) for h in histories.values())
    base=prev
    options=[]
    transitions={}
    for j in eligible:
        history=histories.get(j,())
        g=messages[j]
        send,skip,paid,saved=b.alternatives(t,g,actual[j],history,False)
        base+=paid-b.charge(history)
        transitions[j]=send,skip
        options.append((saved-paid,j,int(bool(g&b.ACTIVE))))
    options.sort()
    assert 0<=base<=prev<=b.CAP
    k=selection(mode,t,base,options)
    if mode=='Reserve':
        assert not histories and base==0
        # Independent implementation of the equivalent fifth-slot rule.
        costs=[v for v,_,act in options if act]
        count=sum(act for _,_,act in options[:k])
        assert count==int(t==4 and bool(costs) and min(costs)<=b.CAP-6*R)
        assert k==len(options)-len(costs)+count
    skip={j for _,j,_ in options[:k]}
    sent=[]
    released=rescued=inactive=0
    for j in eligible:
        old=histories.get(j,())
        nxt=transitions[j][int(j in skip)]
        if j not in skip:
            sent.append(j)
            credit=b.charge(old)-b.charge(nxt)
            released+=credit
            rescued+=int(credit>0)
            inactive+=int(not (messages[j]&b.ACTIVE))
        if nxt:histories[j]=nxt
    risk=base+sum(z for z,_,_ in options[:k])
    assert risk==sum(b.charge(h) for h in histories.values())<=b.CAP
    return sent,risk,released,rescued,inactive

def schedule(records,order,slots,mode,expected=None,probe=False):
    actual=[0]*len(records)
    history={}
    usage=[]
    for t in range(6):
        msg=[b.request(z,t,k) for z,k in zip(records,actual)]
        eligible=[j for j in order[t] if msg[j]&b.RISE][:slots]
        if expected is not None:assert sorted(eligible)==expected[t]
        issued,risk,credit,alter,other=step(t,eligible,msg,actual,history,mode,probe)
        for j in issued:actual[j]|=1<<t
        assert risk<=b.CAP and all(z>>t==1 for z in (actual[j] for j in issued))
        usage.append((len(eligible),len(issued),risk,credit,alter,other))
    if mode in MODES[:2] and probe:
        assert (actual,history,usage)==b.schedule(records,order,slots,mode,expected,probe)
    return actual,history,usage

def audit():
    # Complete tables of the possible single current omission with no earlier omissions.
    cheapest=[]
    examples={}
    for t in range(6):
        fees=sorted(b.charge(((t,g),)) for g in range(1<<t))
        cheapest.append(F(fees[0],b.UNIT))
        if t<4:assert fees[0]>b.CAP-6*R
        if t==4:assert 2*fees[0]>b.CAP-5*R
    assert cheapest[-1]==F(R,b.UNIT)
    price=b.CAP//4
    assert cheapest[2]>F(price,b.UNIT)>=cheapest[3]
    p=F(73,10)
    case=(tuple(map(F,('8.72','9.08','1.3','1.42','.9','1.1'))),p,
       (F(38,5),)*6,tuple(F(282+50*i,125) for i in range(6)))
    entry=check.entry(case)
    for mode in MODES:
        s,h,u=schedule([entry]*119,[range(119)]*6,119,mode,probe=True)
        examples[mode]=dict(omitted=sum(6-i.bit_count() for i in s),per_round=[a-c for a,c,*_ in u])
    assert examples['Update']['omitted']==19 and examples['Last']['omitted']==7
    return dict(prices=[str(c) for c in cheapest],examples=examples,bank=R)

if __name__=='__main__':
    assert __debug__
    print('PASS',audit())
