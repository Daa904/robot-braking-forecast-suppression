"""A45. Two-pair tight count reversal under the group risk constraint.
Only standard-library integer and rational arithmetic. Construct every
pathwise optimum from a sufficient certificate and a necessary witness.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from hashlib import sha256
import argparse,json
from . import finite as c,bitmap as b,reserve as r,check_map as check

BASE=Path(__file__).resolve().parents[2]/'实验结果'/'末轮代价45'
SPEC='405237f8ed171e6a9d940c902875bbb99cc55f9fcc66ef551aaf5559b240c22f'
D=F(3,100)
P=F('7.30')
BOX=tuple(map(F,('6.8','9.2','1.30','1.60','.8','1.2')))
TIMES=tuple(F(282+50*i,125) for i in range(6))
TESTS=[(F(d),F('1.36'),F(1)) for d in ('7.32','8.9')]
pairs=((760,720,720,755,760,765),(720,720,720,760,720,760))
def paths(busy):
    return [(BOX,P,tuple(F(u,100) for u in y[:5]+((y[-1] if busy else 720),)),TIMES) for y in pairs]

def report_schedules(raw):
    info=[check.entry(u) for u in raw]
    dest={}
    for name in r.MODES:
        order=[range(len(info))]*6
        grant,history,log=r.schedule(info,order,len(info),name,probe=True)
        dest[name]=dict(count=sum(x.bit_count() for x in grant),traces=grant,
                      charges=[str(F(x[2],b.UNIT)) for x in log])
    return dest

def witness(case,mask,t):
    data=c.rational(case,t)
    c.check(data)
    T=mask&((1<<t)-1)
    return tuple(F(c.direct(data,T,x),c.DEN) for x in TESTS)

def fees(case,mask,t):
    # Individual word envelope for the given prefix.
    data=c.rational(case,t)
    act,guards=check.d.facts(data)
    actual=mask&((1<<t)-1)
    loses=tuple((i,guards[i]&actual) for i in c.BITS[act&~actual])
    return F(b.charge(loses),b.UNIT)

def audit_paths(busy):
    raw=paths(busy)
    reward=report_schedules(raw)
    offers=[check.entry(u)[0] for u in raw]
    for u,n in zip(raw,offers):
        assert check.entry(u)[1]==n
    verdicts=[]
    for chosen in product(*(c.SUB[n] for n in offers)):
        need=[]
        safe=[]
        for t in range(1,7):
            bounds=[max(witness(u,m,t)) for u,m in zip(raw,chosen)]
            need.append(min(F(1),sum(bounds)))
            safe.append(min(F(1),sum(fees(u,m,t) for u,m in zip(raw,chosen))))
            assert need[-1]<=safe[-1]
        # Keep the exact necessary and sufficient decisions separate.
        assert (max(need)<=D)==(max(safe)<=D),(busy,chosen,need,safe)
        verdicts.append(dict(mask=chosen,count=sum(m.bit_count() for m in chosen),
                             slot5=int(bool(chosen[0]&16)),lower=need,upper=safe,
                             passes=max(safe)<=D))
    ok=[z for z in verdicts if z['passes']]
    assert all(x['mask'][0]&9==9 and x['mask'][1]&8 for x in ok)
    minimum=[min(x['count'] for x in ok if x['slot5']==k) for k in [0,1]]
    assert minimum==([5,4] if busy else [3,4])
    assert reward['Last']['count']==minimum[1] and reward['Reserve']['count']==minimum[0]
    for state in reward.values():
        assert tuple(state['traces']) in [x['mask'] for x in ok]
    return dict(total=len(verdicts),feasible=len(ok),minimum=minimum,
                rules=reward,cases=verdicts)

def formula():
    # With q lost and l successful, compute the exact price of an isolated tail.
    p,a=F(1,20),F(7,10)
    rho=(a-p)/(1-p)
    def g(i):return p+(1-p)*rho**i
    def cost(i):return p*(1-g(i))
    x,y=paths(True)
    assert check.entry(x)[2+4]&15==9
    assert check.entry(x)[2+5]&31==17 and check.entry(y)[2+5]&31==8
    at4=witness(x,1,4)[1]
    final=witness(x,9,6)[1]
    early=witness(x,41,6)[0]
    second=witness(y,8,6)[1]
    assert at4==cost(3)>D
    # The necessary slot-6 event alone suffices. Slot 5 can also trigger.
    assert final>=cost(5)>D
    assert early==p*g(3)*(1-a) and second==cost(2) and D<early+second<1
    assert 1-(1-early)*(1-second)>D
    assert fees(x,25,6)+fees(y,8,6)<=D
    assert fees(x,9,5)<=D-6*F(64,15625)
    # The same marginal word law can be used for both pairs.
    # Their respective distances differ; hidden states are chosen jointly.
    q=F(4,7)
    ratio=max((4-q)/3,(4+q)/4)
    assert (4-q)/3==(4+q)/4==ratio==F(8,7)
    return dict(required4=at4,required6=final,only6=cost(5),combined_ind=1-(1-early)*(1-second),j5_after6=early,k6=second,combined=early+second,
             last_end=fees(x,25,6)+fees(y,8,6),reserve5=fees(x,9,5),
             random=q,ratio=ratio,additive=F(1,2))

def count_bound():
    # Before the fifth decision there are no earlier charged omissions.
    minimum=[min(F(b.charge(((i,s),)),b.UNIT) for s in range(1<<i)) for i in range(6)]
    floor=minimum[-1]
    cap=D-6*floor
    assert D//floor==7
    assert min(minimum[:4])>cap and minimum[4]<=cap and 2*minimum[4]>D-5*floor
    accepted=[s for s in range(16) if F(b.charge(((4,s),)),b.UNIT)<=cap]
    assert accepted==[9,11,13,15]
    checks=0
    # k active omissions in Last. If j is one of them, its own fee is
    # at least floor. At least k-2 unchanged active omissions still fit.
    for k in range(2,8):
        no_j=F(k-2,k)*D
        yes_j=F(k-2,k-1)*(D-floor)
        assert max(no_j,yes_j)<=D-cap
        checks+=2
    return dict(minimum=minimum,accepted=accepted,price_limit=cap,inequalities=checks)

def run():
    assert __debug__
    return dict(abstract=count_bound(),formula=formula(),quiet=audit_paths(False),busy=audit_paths(True))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--create',action='store_true')
    args=parser.parse_args()
    assert sha256((BASE/'方案.md').read_bytes()).hexdigest()==SPEC
    data=run()
    data.update(protocol=SPEC,code={Path(n).name:sha256(Path(n).read_bytes()).hexdigest()
        for n in [__file__,c.__file__,b.__file__,r.__file__,check.__file__]})
    encoded=(json.dumps(data,sort_keys=True,default=str,indent=2)+'\n').encode()
    print('A45',data['formula'])
    for k in ('quiet','busy'):
        z=data[k]
        print(k,z['total'],z['feasible'],z['minimum'],z['rules'])
    target=BASE/'proof.json'
    if args.create and not target.exists():
        with target.open('xb') as f:f.write(encoded)
    if target.exists():assert encoded==target.read_bytes()
    print('PASS',sha256(encoded).hexdigest())

if __name__=='__main__':main()
