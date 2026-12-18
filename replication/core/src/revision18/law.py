"""A36 algebra of stationary six-slot events. Pure integer polynomials, no root solver."""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd,comb
from itertools import product

def trim(x):
    v=list(x)
    while len(v)>1 and v[-1]==0:v.pop()
    return tuple(v)

def add(*args):
    out=[0]*max(map(len,args))
    for a in args:
        for i,x in enumerate(a):out[i]+=x
    return trim(out)

def mul(x,y):
    a=[0]*(len(x)+len(y)-1)
    for i,z in enumerate(x):
        for j,w in enumerate(y):a[i+j]+=z*w
    return trim(a)

def scale(n,x):return trim(n*v for v in x)

def product_poly(*args):
    a=(1,)
    for b in args:a=mul(a,b)
    return a

def deriv(a):return tuple(i*z for i,z in enumerate(a) if i) or (0,)

def evaluate(a,n,d=1):
    # Return the numerator over d**degree, not reduced.
    v=0
    p=1
    for k in reversed(a):
        v=n*v+k*p
        p*=d
    return v

def sign(v):return int(v>0)-int(v<0)

def primitive(a):
    a=trim(a)
    g=gcd(*a)
    return a if g==0 else tuple(x//g for x in a)

def common(x,y):
    x=primitive(x); y=primitive(y)
    while y!=(0,):
        if len(y)==1:return (1,)
        while len(x)>=len(y) and x!=(0,):
            x=primitive(add(scale(y[-1],x),scale(-x[-1],(0,)*(len(x)-len(y))+y)))
        x,y=y,x
    return primitive(x)

def increasing(a,l,h):
    # Exact Bernstein coefficients for the derivative on [l,h].
    b=deriv(a)
    d=len(b)-1
    c=[sum(z*comb(i,k)*l**(i-k)*(h-l)**k for i,z in enumerate(b) if i>=k) for k in range(d+1)]
    return min(sum(c[k]*F(comb(i,k),comb(d,k)) for k in range(i+1)) for i in range(d+1))>0

class Cut:
    """A rational value, or the unique simple zero of an increasing polynomial."""
    def __init__(self,name,poly,left='0.39',right='0.96'):
        self.name=name
        self.poly=primitive(poly)
        a,b=F(left),F(right)
        if a==b:
            assert evaluate(self.poly,a.numerator,a.denominator)==0
            self.den=a.denominator
            self.lo=self.hi=a.numerator
            return
        assert increasing(self.poly,a,b),name
        d=1<<80
        l=int(d*a)+1
        h=int(d*b)
        assert evaluate(self.poly,l,d)<0<evaluate(self.poly,h,d),name
        while h-l>1:
            m=(l+h)//2
            if evaluate(self.poly,m,d)<0:l=m
            else:h=m
        self.lo,self.hi,self.den=l,h,d
    def info(self):
        return dict(name=self.name,poly=self.poly,lo=self.lo,hi=self.hi,den=self.den,
                    approx=float(F(self.lo+self.hi,2*self.den)))
    @lru_cache(None)
    def at(self,poly,left=False):
        if poly==(0,):return 0
        n,h,d=self.lo,self.hi,self.den
        t=evaluate(poly,n,d)
        if n==h:
            if t:return sign(t)
        elif len(poly)==1 or abs(t)>sum(i*abs(v) for i,v in enumerate(poly))*d**(len(poly)-2):
            # Lipschitz bound on [0,1] over an interval of length 1/d.
            return sign(t)
        else:
            shared=common(self.poly,poly)
            assert len(shared)>1 and evaluate(shared,n,d)*evaluate(shared,h,d)<=0,(self.name,poly)
        return -self.at(deriv(poly),True) if left else 0

def rational(value,name=None):
    v=F(value)
    return Cut(name or str(value),(-v.numerator,v.denominator),v,v)

A=(0,1)
B=(1,-1)
def edge(name,gaps,extra=False):
    # Product of conditional erasures over successive gaps, minus 2/5.
    d=1
    out=(1,)
    for g in gaps:
        k=19**(g-1)
        d*=20*k
        out=mul(out,add((k,),product_poly(*([(-1,20)]*g))))
    if extra:
        assert gaps==[1,3]
        out=add(out,scale(-d//19,product_poly(A,A,B,B)))
    return Cut(name,add(scale(5,out),(-2*d,)),left='0.63' if extra else '0.39')

ROOTS=[rational('0.05','base'),edge('u1',[1]),
       Cut('v0',add((3,),scale(-5,mul(B,(1,0,1))))),
       edge('g2',[2]),edge('u2',[1,1]),edge('g3',[3]),edge('v1',[1,2]),edge('u3',[1,1,1]),
       edge('g4',[4]),edge('v2',[1,3]),edge('v3',[1,3],True),
       edge('g22',[2,2]),edge('v4',[1,1,2]),edge('u4',[1,1,1,1]),
       edge('u5',[1,1,1,1,1]),rational('0.95','end')]
assert all(F(x.hi,x.den)<F(y.lo,y.den) for x,y in zip(ROOTS,ROOTS[1:]))
BY_NAME={a.name:a for a in ROOTS}
def root(v):return BY_NAME[v] if v in BY_NAME else rational(v)

DEN=20*19**5
# Constant probability p=1/20. The variable is alpha.
def law(w):
    z=(1,) if w&1 else (19,)
    for j in range(1,6):
        edge=(w>>(j-1))&3
        z=mul(z,[(18,1),(19,-19),(1,-1),(0,19)][edge])
    return z
MASS=tuple(law(w) for w in range(64))
assert add(*MASS)==(DEN,)
@lru_cache(None)
def residual(event):
    return primitive(add((-3*DEN,),*(scale(100,z) for j,z in enumerate(MASS) if (event>>j)&1)))

def fits(event,point,left=False):
    return point.at(residual(event),left)<=0

if __name__=='__main__':
    for cut in ROOTS:
        print(cut.name,cut.info()['approx'],cut.poly)
        assert cut.at(cut.poly)==0 and cut.at(cut.poly,True)==-1
