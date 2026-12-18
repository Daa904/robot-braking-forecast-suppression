"""A39. Exact six-slot certificates. Pure Python, rational data, no root isolation.

The hidden state is common to every word. Inputs are immutable tuples
((d0,d1,v0,v1,b0,b1), P, Y[:n], f[:n]); time and length units are SI.
The independent certificate tests also verify the reduction of the law.
"""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod,lcm,isqrt
from typing import NamedTuple

U,T,X=F(3,10),F(1,50),F(9,100)
CAP=F(3,100)
BITS=tuple(tuple(i for i in range(6) if m>>i&1) for m in range(64))
SUB=tuple(tuple(x for x in range(m+1) if x&m==x) for m in range(64))

def weights():
    p,a=F(1,20),F(7,10)
    q=p*(1-a)/(1-p)
    trans=((1-q,q),(1-a,a))
    out=[]
    for w in range(64):
        er=[w>>j&1 for j in range(6)]
        out.append((p if er[0] else 1-p)*prod(trans[i][j] for i,j in zip(er,er[1:])))
    den=lcm(*(x.denominator for x in out),CAP.denominator)
    assert sum(out)==1
    return tuple(int(x*den) for x in out),den

MASS,DEN=weights()
LIMIT=int(CAP*DEN)
BAD=tuple(tuple(sum(1<<w for w in range(64) if not (w>>i&1) and w&g==g)
                for g in range(64)) for i in range(6))

@lru_cache(None)
def fails(event):
    return sum(m for i,m in enumerate(MASS) if event>>i&1)>LIMIT

def tuples_for(n,sent):
    om=BITS[((1<<n)-1)^sent]
    return product((-1,*SUB[sent]),repeat=len(om))

def logical_event(n,sent,guards):
    e=0
    for i,g in zip(BITS[((1<<n)-1)^sent],guards,strict=True):
        if g>=0:e|=BAD[i][g]
    return e

@lru_cache(None)
def frontier(n,sent):
    # -1 discards a requirement. g>=0 allows only members of g as protectors.
    assert 1<=n<=6 and 0<=sent<(1<<n)
    om=BITS[((1<<n)-1)^sent]
    result=[]
    for gs in tuples_for(n,sent):
        if not fails(logical_event(n,sent,gs)):continue
        for j,g in enumerate(gs):
            if g<0:continue
            larger=[g|1<<l for l in BITS[sent^g]] if g!=sent else [-1]
            if any(fails(logical_event(n,sent,gs[:j]+(h,)+gs[j+1:])) for h in larger):
                break
        else:
            result.append(tuple((i,sent^g) for i,g in zip(om,gs) if g>=0))
    return tuple(sorted(result,key=lambda v:(len(v),sum(m.bit_count() for _,m in v),v)))

def rational(data,n):
    box,p,y,f=data
    return tuple(map(F,box)),F(p),tuple(map(F,y[:n])),tuple(map(F,f[:n]))

def check(data):
    (dl,dh,vl,vh,bl,bh),p,y,f=data
    assert 1<=len(y)==len(f)<=6
    assert 0<dl<=dh and vl<=vh and bl<=bh
    assert F(13,10)<=vl and vh<=F(161,100) and bl>=F(4,5) and p>=F(137,20)
    assert dl>=vh**2/(2*bl) and min(f)>=0 and max(f)+X<=F(439,100)
    assert all(x+X<j for x,j in zip(f,f[1:]))
    assert p>max(f)+T+(vh-U)/bl
    assert all(isinstance(x,(int,F)) for x in (*data[0],p,*y,*f))

# An endpoint is r + sqrt(t), using positive square roots only. All
# coefficients are rational; no comparison uses a float or a tolerance.
class Root(NamedTuple):
    r:F
    t:F=F(0)

    def sign(self,coefs):
        a,b=F(0),F(0)
        for c in reversed(coefs):
            a,b=a*self.r+b*self.t+c,a+b*self.r
        if not self.t or not b:return (a>0)-(a<0)
        if not a or (a>0)==(b>0):return 1 if b>0 else -1
        z=a*a-b*b*self.t
        return ((z>0)-(z<0))*(1 if a>0 else -1)

    def below(self,other):
        if self.sign((-other.r,1))<0:return True
        return self.sign((other.r**2-other.t,-2*other.r,1))<0

    def under(self,bits):
        # Used for witnesses AFTER an exact yes verdict.
        scale=1<<bits
        m=isqrt((self.t.numerator*scale**2)//self.t.denominator)
        return self.r+F(m-1,scale)

def at(poly,x):
    a=F(0)
    for c in reversed(poly):a=a*x+c
    return a

def interval(lo,hi,concave,rising):
    """Upper limit of a nonempty intersection or None. Strict tests only."""
    if lo==hi:return Root(lo) if all(at(p,lo)>0 for p in concave+rising) else None
    top=Root(hi)
    for a,b,c in concave:
        assert c<=0
        if not c:
            if b>=0:
                if a+b*hi<=0:return None
                continue
            r=Root(-a/b)
        else:
            z=b*b-4*a*c
            if z<=0:return None
            r=Root(-b/(2*c),z/(4*c*c))
        if r.below(top):top=r
        if top.sign((-lo,1))<=0:return None
    for a,b,c in concave:
        v=top.sign((a,b,c))
        if v<0 or (not v and top.sign((b,2*c))>=0):return None
    if any(top.sign(p)<=0 for p in rising):return None
    return top

def alternatives(data,i,forbid):
    # For each omission i choose the first forbidden guard too late.
    # All earlier forbidden guards have to be weak. All later ones are late.
    _,p,y,f=data
    m=p
    if y[i]<=p:return
    for j in BITS[forbid]:
        g=f[j]+X
        if g>f[i]+T:yield (i,m,g)
        m=max(m,y[j])
        if m>=y[i]:return
    yield (i,m,None)

def geometry(data,terms):
    """Eliminate d and beta=1/(2b) for one fixed late/weak choice."""
    (dl,dh,vl,vh,bl,bh),p,y,f=data
    w0,w1=vl-U,vh-U
    q0,q1=F(1)/(2*bh),F(1)/(2*bl)
    c=min(y[i] for i,_,_ in terms)
    # C=(w+u)(c-w*tau/u), A=w(f_i+tau)+um, B=w(g_j-tau)+uY_i.
    c0,c1,c2=U*c,c-T,-T/U
    tests=[(c0+U**2*q0-dl,c1,c2-q0)]
    recent=[]
    lower=[]
    for i,m,g in terms:
        if y[i]-m<=w0*T/U:return None
        a,b=U*m,f[i]+T
        lower.append((a,b))
        tests.extend(((y[i]-m,-T/U,F(0)),(dh-a-U**2*q0,-b,-q0),
                      (c0-a,c1-b,c2-2*q0)))
        if g is not None:
            assert g>b
            recent.append((U*y[i],g-T))
    rise=[]
    for j,k in recent:
        tests.extend((j-a,k-b,F(0)) for a,b in lower)
        rise.append((j+U**2*q1-dl,k,q1))
        # Positive iff [(w^2+u^2) C + (w^2-u^2) B]/(2w^2)>dl.
        # The normalized quantity is increasing, not necessarily its numerator.
        rise.append((U**2*(c0-j),U**2*(c1-k),c0+j+U**2*c2-2*dl,c1+k,c2))
    end=interval(w0,w1,tests,rise)
    if end is None:return None
    return end,tests,rise,lower,recent,c

def witness(data,certificate):
    """Produce a rational state after a YES. No iteration is needed to decide."""
    (dl,dh,vl,vh,bl,bh),p,y,f=data
    end,tests,rise,lower,recent,c=certificate
    if vl==vh:w=vl-U
    else:
        bits=8
        while True:
            w=end.under(bits)
            if vl-U<w<vh-U and all(at(z,w)>0 for z in tests+rise):break
            bits*=2
    v=w+U
    Q,V=w*w+U*U,w*w-U*U
    C=v*(c-w*T/U)
    L=max(a+b*w for a,b in lower)
    B=min((j+k*w for j,k in recent),default=None)
    low=F(1)/(2*bh)
    if B is not None:low=max(low,(dl-B)/Q)
    high=min(F(1)/(2*bl),(dh-L)/Q,(C-dl)/V,(C-L)/(2*w*w))
    assert low<=high
    beta=(low+high)/2
    d0,d1=max(dl,L+Q*beta),min(dh,C-V*beta)
    if B is not None:d1=min(d1,B+Q*beta)
    d=(d0+d1)/2
    assert d0<=d1 and dl<=d<=dh and L+Q*beta<d<C-V*beta
    assert B is None or d<B+Q*beta
    return d,v,F(1)/(2*beta)

def direct(data,sent,state):
    """Slow independent physical verification on one state, no guard logic."""
    (dl,dh,vl,vh,bl,bh),p,y,f=data
    d,v,b=state
    assert dl<=d<=dh and vl<=v<=vh and bl<=b<=bh
    def h(z):
        return max(F(0),min(d/v-v/(2*b),(d-U*z-((v-U)**2+U**2)/(2*b))/(v-U)))
    z=[max(f[i]+(X if sent>>i&1 else 0),h(t)) for i,t in enumerate(y)]
    baseline=h(p)
    mass=0
    for w,prob in enumerate(MASS):
        retained=reference=baseline
        for i,t in enumerate(z):
            if w>>i&1:continue
            if sent>>i&1:retained=min(retained,t)
            if y[i]>p:reference=min(reference,t)
        if retained-reference>T:mass+=prob
    return mass

def decide(data,sent,counter=None,validate=False,active=None,guards=None):
    """True iff safe to omit. Optional certified hints prune impossible patterns.

    active contains every possibly effective index. guards[i] includes only
    indices that protect i for every admissible state and delivery.
    """
    check(data)
    _,p,y,f=data
    n=len(y)
    assert 0<=sent<1<<n and all(y[j]>p for j in BITS[sent])
    total=0
    for required in frontier(n,sent):
        if active is not None and any(not(active>>i&1) for i,_ in required):continue
        if guards is not None and any(guards[i]&g for i,g in required):continue
        if counter is not None:counter['candidate']+=1
        choices=[tuple(alternatives(data,i,g)) for i,g in required]
        for terms in product(*choices):
            total+=1
            cert=geometry(data,terms)
            if cert is None:continue
            if counter is not None:
                counter['unsafe']+=1
                counter['conjunctions']+=total
                counter['peak']=max(counter['peak'],total)
            if validate:
                x=witness(data,cert)
                assert direct(data,sent,x)>LIMIT
            return False
    if counter is not None:
        counter['safe']+=1
        counter['conjunctions']+=total
        counter['peak']=max(counter['peak'],total)
    return True
