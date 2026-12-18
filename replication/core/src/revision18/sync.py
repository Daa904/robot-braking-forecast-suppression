"""A55. Sharp synchronization thresholds for the maximum 4C.
No sampled inputs. All inequalities in the certificates use integers or rational numbers.
"""
from fractions import Fraction as Q
from math import prod
from itertools import product
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json,argparse
from . import profiles as old
D=Q(3,100)
P=Q(1,20)
A=Q(7,10)
E=Q(1,50)
C=119
BASE=Path(__file__).resolve().parents[2]/'实验结果'/'同步边界55'
SPEC='29eb3cdca7b7421c7287071e3ff71bf3fd3215507f912b4cbdaed2e66bf12d27'

def r(a,g,p=P):
    return p+(1-p)*((a-p)/(1-p))**g

def beta(a):
    return P*(r(a,2)-a**5)

def der(a):
    return 40*a-2-95*a**4

def isolate():
    l,h=Q(732,1000),Q(733,1000)
    assert 40-380*A**3<0 and der(l)>0>der(h)
    for step in range(90):
        m=(l+h)/2
        if der(m)>0:l=m
        else:h=m
    # Interval evaluation including both endpoints.
    lo,hi=P*(r(l,2)-h**5),P*(r(h,2)-l**5)
    assert hi-lo<Q(1,10**25)
    assert Q(15,1000)<lo<hi<Q(17,1000)
    return (l,h),(lo,hi)

@lru_cache(None)
def words(a,p=P):
    t=p*(1-a)/(1-p)
    w=tuple((p if s&1 else 1-p)*prod((a if i else t) if j else (1-a if i else 1-t)
                    for i,j in zip(bits,bits[1:]))
            for s in range(64) for bits in [tuple((s>>j)&1 for j in range(6))])
    assert sum(w)==1
    return w

def prob(ev,a,p=P):
    w=words(a,p)
    return sum((w[i] for i in ev),Q())

def harmful(s,o):
    # All retained forecasts erased and at least one active omission delivered.
    assert s&o==0
    return frozenset(w for w in range(64) if w&s==s and w&o!=o)

def word_check():
    n=0
    for p,a in product((Q(1,50),P),(A,Q(732,1000),Q(3,4),Q(19,20))):
        for t in range(1,7):
            for o in range(1<<t):
                b=prob(harmful(((1<<t)-1)^o,o),a,p)
                assert b==old.bill(t,o,a,p)
                n+=1
    return n

def efficient():
    # Characterize necessary equality cases of  a<=2s. Positions can be unused.
    out=[]
    for code in product(range(3),repeat=6):
        if code.count(2)<2*code.count(1) or 2 not in code:continue
        sent=omit=0
        for j,k in enumerate(code):
            if k==1:sent|=1<<j
            if k==2:omit|=1<<j
            if prob(harmful(sent,omit),A)>D:break
        else:
            assert code.count(2)==2*code.count(1)
            out.append(''.join('.SO'[k] for k in code))
    ref=['.'*j+'SOO'+'.'*(3-j) for j in range(4)]+['SSOOOO','SOSOOO','SOOSOO']
    assert sorted(out)==sorted(ref),out
    return out

def agreement(q,e,k):
    assert k>=1
    return min(k*q,Q(1),q+e*Q(k-1,k))

def branch(q,e,k):
    return (1-e)*q+e*min(1,k*q)

def common_mass(a,k,e,main,extra=frozenset()):
    # A submeasure of the common draw is replaced by a single-hit experiment.
    # Off the diagonal, one of k links draws from the conditional bad law.
    # The other links share a good word outside the entire union.
    table=words(a)
    bad=prob(main,a)
    union=main|extra
    good=1-prob(union,a)
    assert bad>=e/k and good>=e*(k-1)/k
    ba=[table[i]/bad if i in main else Q() for i in range(64)]
    ga=[table[i]/good if i not in union else Q() for i in range(64)]
    assert sum(ba)==sum(ga)==1
    split=[e*(x+(k-1)*y)/k for x,y in zip(ba,ga)]
    rem=[t-u for t,u in zip(table,split)]
    assert min(rem)>=0 and sum(rem)==1-e
    # Any other links copy the first one during the split.
    assert all(t==v+e*x/k+e*(k-1)*y/k for t,v,x,y in zip(table,rem,ba,ga))
    result=sum(rem[i] for i in union)+e
    assert result==prob(union,a)+e*Q(k-1,k)
    return result

def extremes():
    (l,h),(v,w)=isolate()
    assert D-v<Q(14,1000)
    # At a vote of 4C, each first-round admission is an SS, SOS, SOOS
    # or SOO (3-slot) member. The first three decisions constrain these.
    assert P*(1-A**2)==Q(255,10000)
    assert P*(A-A**5)==Q(265965,10000000)
    assert P*(1-A**2)+(D-w)/2>D and P*(A-A**5)+(D-w)/2>D
    # If at most one SS and one SOO/SOOS, K>=C-2 are SOS. The
    # residual allowance is at most .016 for every C>=8 in the local test.
    assert (D-v)*Q(8,7)<Q(16,1000)
    e=Q(16,1000)
    lo,hi=Q(732,1000),Q(733,1000)
    d2=P*lo*(1-hi)
    d4=P*(1-r(hi,2))*(1-hi)/19
    dlate=(1-P)*(1-(1-lo)/19)**2*(1-hi)**2/19
    assert d2>e*Q(2,8*6)
    assert min(d4,dlate)>e*Q(1,8*7)
    assert (1-P)*(1-(1-lo)/19)**5>e
    # Bounds for the fixed-marginal mixture, including a late triple.
    assert 105*P*(r(l,3)-h**5)>1
    assert P*(1-hi**2)>w and P*(1-A**2)>w
    assert P*(r(hi,3)-lo**5)>P*(r(lo,3)-hi**5)
    assert P*(r(h,3)-l**5)<Q(1,104)<Q(1,103)
    top=harmful(5,58)
    early=harmful(3,60)
    late=harmful(9,54)
    tail=harmful(8,48)
    count=0
    for a in (lo,hi,l,h):
        assert prob(top,a)==beta(a)
        assert prob(early-top,a)>=d2
        assert prob(late-top,a)>=d4 and prob(tail-top,a)>=dlate
        for n in (8,9,32,104,105,119,512):
            for b,c in product((0,1),repeat=2):
                k=n-b-c
                for other in ([late,tail] if c else [frozenset()]):
                    plus=other|(early if b else frozenset())
                    q=common_mass(a,k,e,top,plus)
                    assert (q>beta(a)+e*Q(n-1,n)) if b+c else (q==beta(a)+e*Q(n-1,n))
                    count+=1
    # The interval extends past .016 for neither model at the critical e.
    def cut(q,kind):
        return (D-q)*C/(C-1) if kind=='A' else (D-q)/(1-q)
    ea=(cut(w,'A'),cut(v,'A'))
    em=(cut(w,'M'),cut(v,'M'))
    assert ea[1]<em[0]
    for alpha in (l,h):
        assert agreement(beta(alpha),Q('0.01364256'),119)<D<agreement(beta(alpha),Q('0.01364257'),119)
        assert branch(beta(alpha),Q('0.01375448'),119)<D<branch(beta(alpha),Q('0.01375449'),119)
    return dict(a=(l,h),q=(v,w),agreement=ea,mixture=em,
                additional=(d2,d4,dlate),checks=count)

def two_percent():
    # Upper: each late singleton can be split across links.
    q2=P*(1-A)
    q3=P*A*(1-A)
    assert agreement(q2,E,4)==D<agreement(q2,E,5)
    assert agreement(q3,E,40)==D<agreement(q3,E,41)
    assert common_mass(A,5,E,harmful(1,2))>D
    assert common_mass(A,41,E,harmful(3,4))>D
    # With any second-slot omission, the old singleton increases shared mass.
    new=harmful(3,4)
    old2=harmful(5,2)
    assert not new&old2
    assert common_mass(A,40,E,new,old2)>D
    assert common_mass(A,28,E,new,old2)>D
    # Lower: all C send rounds 1,2,4, omit 5,6, and 40 omit 3 as well.
    # Every event on rounds 4 through 6 is contained in the same event.
    for t in (4,5,6):
        for s in (11,15):
            assert harmful(s,((1<<t)-1)^s)<=harmful(11,52)
    # a^3(1-a^2) is maximized at sqrt(3/5)<.775. Extra term
    # a*p*(1-a)^2/(1-p) is decreasing here.
    bound=P*(Q(3,5)*Q(775,1000)*Q(2,5)+A*(1-A)**2/19)
    assert bound+E<D
    return dict(lower=2*C+40,upper=3*C+40,late_bound=bound,third=D)

def main(create):
    assert __debug__
    assert sha256((BASE/'方案.md').read_bytes()).hexdigest()==SPEC
    record=dict(words=word_check(),profiles=efficient(),thresholds=extremes(),two_percent=two_percent(),
                files={p.name:sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),Path(old.__file__),BASE/'方案.md']})
    raw=(json.dumps(record,default=str,ensure_ascii=False,indent=2)+'\n').encode()
    dest=BASE/'certificate.json'
    if create:
        with dest.open('xb') as f:f.write(raw)
    if dest.exists():assert dest.read_bytes()==raw
    print('PASS A55',record['words'],record['profiles'],record['two_percent'])
    for key,value in record['thresholds'].items():
        print(key,tuple(map(float,value)) if isinstance(value,tuple) else value)
    print(sha256(raw).hexdigest())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--create',action='store_true')
    main(p.parse_args().create)
