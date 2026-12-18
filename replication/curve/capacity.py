"""A58. Exact breakpoints for maximum active omissions. Python >= 3.10, stdlib.
No dependence on the simulation, Webots, any external service or fitting package.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import csv, io, json

HERE=Path(__file__).resolve().parent
ROOT=HERE if (HERE/'protocol.md').is_file() else HERE.parents[1]/'实验结果'/'容量全段58'
SPEC='21f94e521b2d96666d9bb2bda5a0664b784e3053e145378a5737716fb042cc39'
P,D=Q(1,20),Q(3,100)
AM,A0,AX=Q(7,10),Q(4,5),Q(19,20)
E0,A,TOP=Q(14,1000),Q(195,10000),Q(205,10000)
TOL=Q(1,2**78)
def G(a): return D-P*(a*a+(1-a)**2/19-a**5)
def Gp(a): return (95*a**4-40*a+2)/380
def J(a): return a**3*(1-a)**2/380
def Jp(a): return (3*a*a-8*a**3+5*a**4)/380

def bisect(f,l=AM,r=A0):
    assert f(l)<0<f(r),(f(l),f(r))
    while r-l>TOL:
        b=(l+r)/2
        if f(b)<0:l=b
        else:r=b
    return l,r

# Both branches have absolute derivative <1. Bound values by interval radius.
def bounds(f,interval):
    l,r=interval
    v=f((l+r)/2)
    return v-(r-l),v+(r-l)
def sign(f,interval):
    l,r=bounds(f,interval)
    assert l*r>0,('undecided',l,r)
    return 1 if l>0 else -1
STAR=bisect(Gp)
@lru_cache(maxsize=None)
def solve(N):
    # f and g strictly convex. f has its minimum no later than g's.
    k,h=divmod(N,4)
    assert 89<=k<=125 and 0<=h<4
    f=lambda a:(k*G(a)-h*J(a))/(k-1)
    g=lambda a:G(a)*(k+1)/k
    cross=lambda a:f(a)-g(a)
    mf=bisect(lambda a:k*Gp(a)-h*Jp(a))
    if sign(cross,mf)>0:
        kind,root,key='weighted',mf,(k,h)
    elif sign(cross,STAR)<0:
        kind,root,key='common',STAR,(k+1,0)
    else:
        # On [argmin f,argmin g], f-g is strictly increasing.
        root=bisect(cross,mf[1],STAR[0])
        kind,key='intersection',(k,h)
    lo,hi=bounds(lambda a:max(f(a),g(a)),root)
    assert Q(135,10000)<lo<hi<E0
    if kind=='common':
        assert (lo,hi)==bounds(g,STAR)
    return dict(k=k,h=h,kind=kind,alpha=root,key=key,lo=lo,hi=hi)

def algebra():
    # Convexity and derivative bounds over .70 to .80.
    assert 89*(AM**3-Q(2,19))>3*Q(50,380)
    assert (89*Q(137,380)+3*Q(16,380))/88 < Q(1,2)
    assert Q(90,89)*Q(137,380)<Q(1,2)
    assert Gp(A0)>0 and G(A0)>E0
    assert J(A0)*358>E0
    assert P*(1-AM)+E0<D
    assert P*(Q(1,4)+(1-AM)**2/19)+E0<D
    # E_2 plus the current singleton, versus two earlier emissions at t=3.
    b=Q(9,38000)
    assert Q(255,10000)+min(Q(105,10000),Q(135,20000))>D
    assert Q(255,10000)+min(b*118,Q(135,10000)*Q(118,119))>D
    # For the second staircase, including the extreme d=.001.
    assert 5*Q(15,1000)>D and A*4>Q(15,1000)*5
    assert 4*(TOP-A)<=17*b and (20-1)*TOP<=20*A
    assert Q(147,11875)+A*Q(10,11)>D and 11*P*AM**4*(1-AM)>TOP
    assert Q(3597,380000)+TOP<D
    # (a-p)/(1-p) >= a^3 since a+a^2 >= p/(1-p).
    assert AM+AM**2>P/(1-P)
    assert AM*(1-P)>2*P*(1-AM)
    return dict(alpha=list(map(str,STAR)),g_min=list(map(str,bounds(G,STAR))),
                min_sum_j=str(358*J(A0)),late_plus_high=str(Q(3597,380000)+TOP))

def weight(w,a):
    b=(1-a)/19
    v=P if w&1 else 1-P
    for j in range(1,6):
        r=a if w&(1<<(j-1)) else b
        v*=r if w&(1<<j) else 1-r
    return v
@lru_cache(maxsize=20)
def law(a):
    weights=[weight(w,a) for w in range(64)]
    assert sum(weights)==1
    return weights
def mask_mass(mm,weights):return sum(weights[i] for i in range(64) if mm>>i&1)
@lru_cache(maxsize=256)
def event(transmit,t):
    # All six targets active, earlier successful transmission guards all others.
    bits=(1<<t)-1
    return sum(1<<i for i in range(64) if i&bits!=bits and i&transmit&bits==transmit&bits)

def profiles(c,N):
    if N>3*c:
        k,h=divmod(N,4)
        out={5:N-3*c}
        for j,pos in enumerate((2,4,5,6)):
            out[5|(1<<(pos-1))]=c-k-int(j<h)
    else:
        out={11:N-2*c,15:3*c-N}
    assert min(out.values())>=0 and sum(out.values())==c
    assert sum((6-s.bit_count())*v for s,v in out.items())==N
    return {s:v for s,v in out.items() if v}

@lru_cache(maxsize=10240)
def multiplicities(c,N,t):
    d=Counter()
    for mask,n in profiles(c,N).items():
        v=event(mask,t)
        for w in range(64):
            if v>>w&1:d[w]+=n
    return tuple(d[i] for i in range(64))

def residual(weights,counts,e):
    # Direct fill of residual mass. No envelope minimization or derivatives.
    masses=Counter()
    for w,n in enumerate(counts):masses[n]+=weights[w]
    u=1-masses[0]
    left=e
    cost=0
    for n in sorted(set(masses)-{0},reverse=True):
        take=min(masses[n],left/n)
        cost+=take
        left-=take*n
        if not left:break
    return min(1,u+e-left-cost)

def verify_words():
    done=0
    # Probe all arrangements of two early omissions and at most one late send.
    for a in (AM,Q(73,100),sum(STAR)/2,A0,AX):
        w=law(a)
        F={i for i in range(64) if i&7==7 and i!=63}
        base=sum(w[i] for i in F)
        assert base==P*(a*a-a**5)
        b=P*P/(1-P)*(1-a)**2
        assert base+b==D-G(a)
        assert mask_mass(event(5,6),w)==D-G(a)
        for j in range(2,7):
            mass=w[63^(1<<(j-1))]
            assert mass==(J(a) if j<6 else P*a**4*(1-a))
            assert mass>=J(a)
        for early in (2,4,6):
            for late in (0,8,16,32):
                if late.bit_count()>=early.bit_count():continue
                sends=(7^early)|late
                # Only omitted successes of interest count in this test.
                B={i for i in range(64) if early&~i and sends&~i==0}
                assert not (F&B)
                v=sum(w[i] for i in B)
                assert v>=b+(J(a) if early&4 else 0)
                done+=1
    return done

def small():
    # Exhaust all 27^c assignments of absent, sent or omitted items up to 2 members.
    n=0
    for c in (1,2):
        for rows in product(range(27),repeat=c):
            events=[]
            total=0
            for row in rows:
                tx=om=0
                for j in range(3):
                    q=(row//3**j)%3
                    tx|=(q==1)<<j
                    om|=(q==2)<<j
                total+=om.bit_count()
                events.append({s for s in range(1,8) if s&om and not s&tx})
            if total>2*c:assert set.union(*events)==set(range(1,8))
            n+=1
    return n

def intervals(c):
    # Group equal algebraic values by canonical formula, never by rounding.
    groups=[]
    for n in range(4*c,3*c,-1):
        info=solve(n)
        if groups and groups[-1][1]['key']==info['key']:
            assert groups[-1][1]['lo']==info['lo'] and groups[-1][1]['hi']==info['hi']
        else:
            if groups: assert groups[-1][1]['hi']<info['lo']
            groups.append((n,info))
    for k in range(c,19,-1):
        e=min(TOP,A*k/(k-1))
        if groups[-1][1]['hi']==TOP:break
        assert groups[-1][1]['hi']<e
        groups.append((2*c+k,dict(lo=e,hi=e,k=k,h=0,key=(k,-1),kind='late',alpha=(AM,AM))))
    assert groups[-1][1]['hi']==TOP
    return groups

def actual(c,n,a,t,e):
    return residual(law(a),multiplicities(c,n,t),e)

def check_profile(c,n,info,previous):
    l,r=info['lo'],info['hi']
    a=sum(info['alpha'])/2
    assert 0<=previous<l
    midpoint=(previous+l)/2
    # Six prefix checks at an interior point. A handled right endpoint is feasible.
    for t in range(1,7):
        assert actual(c,n,a,t,midpoint)<=D,(c,n,t,a)
        assert actual(c,n,AM,t,l)<=D,(c,n,t)
    critical=6 if n>3*c else 3
    v=actual(c,n,a,critical,l)
    assert v<=D
    if r<TOP:
        assert D-v<8*TOL and actual(c,n,a,critical,r+16*TOL)>D
    if n<4*c:
        boundary=solve(n+1) if n>=3*c else None
        a1=sum(boundary['alpha'])/2 if boundary else AM
        # Directly refute the next larger count inside each interval.
        assert actual(c,n+1,a1,6 if n>=3*c else 3,midpoint)>D
    if n>3*c:
        k,h=divmod(n,4)
        counts=multiplicities(c,n,6)
        assert max(counts)==k+int(h>0)
        if h and k<c-1 or h==1:
            assert len([q for q in counts if q>k])==h
        if k==c-1 and h>=2:raise AssertionError('a skipped level became optimal')
    return 13+int(r<TOP)+int(n<4*c)

def counterexample():
    # Ignoring earlier limiting prefixes overstates feasibility.
    c=119
    e=TOP
    t=3
    after=actual(c,3*c,AM,6,e)
    early=actual(c,3*c,AM,t,e)
    assert after<D<early
    return dict(disagreement=str(e),third=str(early),sixth=str(after))
def compute():
    audit=dict(protocol=SPEC,script=sha256(Path(__file__).read_bytes()).hexdigest(),
               constants=algebra(),word_tests=verify_words(),local_schedules=small(),
               endpoint_trap=counterexample(),capacities={})
    rows=[]
    for c in (119,123,125):
        steps=intervals(c)
        assert steps[0][0]==4*c
        checks=0
        previous=Q(0)
        for n,info in steps:
            checks+=check_profile(c,n,info,previous)
            l,r=info['lo'],info['hi']
            data=dict(capacity=c,active=n,retained=6*c-n,regime=info['kind'],
                      k=info['k'],h=info['h'],root_low=str(info['alpha'][0]),
                      root_high=str(info['alpha'][1]),upper_lo=str(l),upper_hi=str(r),
                      upper_pct=f'{float(50*(l+r)):.12f}')
            rows.append(data)
            previous=r
        def find(e):
            return next(n for n,i in steps if i['lo']>=e)
        assert find(A)==3*c and find(Q(1,50))==2*c+40 and find(TOP)==2*c+20
        assert find(E0)==3*c
        if c==119:assert find(Q(2,100))==278 and find(Q(195,10000))==357
        audit['capacities'][c]=dict(steps=len(steps),prefix_checks=checks,
           high_steps=sum(n>3*c for n,i in steps),last_upper=str(next(i['hi'] for n,i in reversed(steps) if n>3*c)),
           examples={str(val):find(val) for val in (Q(0),Q(1365,100000),Q(1367,100000),Q(137,10000),E0,A,Q(2,100),TOP)})
    return rows,audit

def main(create):
    spec=ROOT/('protocol.md' if (ROOT/'protocol.md').exists() else '方案.md')
    assert sha256(spec.read_bytes()).hexdigest()==SPEC
    rows,audit=compute()
    stream=io.StringIO()
    wr=csv.DictWriter(stream,fieldnames=rows[0],lineterminator='\n')
    wr.writeheader()
    wr.writerows(rows)
    data={'breakpoints.csv':stream.getvalue(),
          'proof.json':json.dumps(audit,ensure_ascii=False,indent=2)+'\n'}
    for filename,s in data.items():
        f=ROOT/filename
        if create:
            with f.open('xb') as out:out.write(s.encode())
        assert f.read_bytes()==s.encode()
    print('PASS rational breakpoints',len(rows),'rows, capacities',audit['capacities'])
    print('PASS final-only counterexample',audit['endpoint_trap'])
if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--create',action='store_true')
    main(parser.parse_args().create)
