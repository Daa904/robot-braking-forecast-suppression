"""A28. Exact integer comparisons over the physical support of A26."""
from __future__ import annotations
from itertools import chain
import numpy as np

SCALE=100*(1<<53)
U=3*SCALE//10
T=SCALE//50
LAT=9*SCALE//100

def scaled(arr):
    # Stored binary64 values of the visible variables are dyadics >= 0.5.
    assert arr.dtype==np.float64 and np.all((arr>=.5)&(arr<=64.))
    dyadic=np.ldexp(arr,53)
    raw=dyadic.astype(np.int64)
    assert np.array_equal(dyadic,raw.astype(np.float64))
    return raw.tolist()

def strict(dl,dh,vl,vh,b,m,y,f):
    """D_i(m)>T with m>=P on the braking box. All quantities scaled."""
    if y<=m: return False
    w=vl-U
    top=min(vh,U+15*(y-m))
    if U+15*(y-m)<=vl: return False
    if 2*b*(w*(f+T)+U*m)+(w*w+U*U)*SCALE >= 2*b*dh*SCALE: return False
    return (2*b*top*(15*y-(top-U))-15*SCALE*top*(top-2*U))>30*b*dl*SCALE

def timely(dl,vh,bl,y,f,g):
    """Retained delivery no later than z_i+tau throughout the box."""
    if g<=f+T: return True
    w=vh-U
    return 2*bl*(w*(g-T)+U*y)+(w*w+U*U)*SCALE<=2*bl*dl*SCALE

def row(values,verify_timing):
    dl,dh,vl,vh,bl,b,p,*aux=(100*x for x in values)
    y,f=aux[:6],aux[6:]
    # These checks imply C(v) increases for y>P, L>A and C>L if
    # y>m+(v-u)tau/u, as well as a nondegenerate state support.
    assert dl<dh and 2*U<vl<vh<161*SCALE//100 and b>bl>79*SCALE//100
    assert p>=685*SCALE//100 and max(f)+LAT<=439*SCALE//100
    assert min(f)>=0 and all(f[j]+LAT<f[j+1] for j in range(5))
    want=sum(1<<i for i in range(6) if y[i]>p)
    active=0
    guards=[]
    timed=[]
    nr=0
    for i in range(6):
        def test(m):
            return strict(dl,dh,vl,vh,b,m,y[i],f[i])
        on=test(p)
        active|=int(on)<<i
        shield=late=0
        for l in range(6):
            if want>>l&1:
                nr+=1
                if not test(y[l]):
                    shield|=1<<l
                    if verify_timing and on and timely(dl,vh,bl,y[i],f[i],f[l]+LAT):
                        late|=1<<l
        guards.append(shield)
        timed.append(late)
    return want,active,*guards,*timed,6+nr
