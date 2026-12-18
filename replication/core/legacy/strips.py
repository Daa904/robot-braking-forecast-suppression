"""Projected strips from the research implementation."""
from fractions import Fraction as F
from demo import BITSETS as BITS,BAD
U=F(3,10)
T=F(1,50)
X=F(9,100)

def union_event(active,guards,cut,s):
    w=0
    for i in BITS[active&cut&~s]:
        w|=BAD[i][s&guards[i]]
    return w

def inputs(data):
    box,p,y,f=data
    return tuple(map(F,box)),F(p),tuple(map(F,y)),tuple(map(F,f))

def true_event(data,cut,s,x,verify=False):
    """Compute the actual loss words once at a single rational state."""
    (dl,dh,vl,vh,bl,bh),p,y,f=data
    d,v,b=x
    assert dl<=d<=dh and vl<=v<=vh and bl<=b<=bh
    w=v-U
    raw=d-U*p-(w*w+U*U)/(2*b)
    tb=d/v-v/(2*b)
    def h(m):
        return max(0,min(tb,(raw-U*(m-p))/w))
    h0=h(p)
    z=[max(f[i]+(X if s>>i&1 else 0),h(y[i])) for i in range(6)]
    ok=sum(1<<i for i in BITS[cut^s] if z[i]+T<h0)
    prot=[sum(1<<l for l in BITS[s] if z[l]<=z[i]+T) for i in range(6)]
    event=union_event(ok,prot,cut,s)
    if verify:
        direct=0
        for word in range(64):
            hs=min([h0]+[z[i] for i in BITS[s&~word]])
            hr=min([h0]+[z[i] for i in BITS[cut&~word] if y[i]>p])
            if hs>hr+T: direct|=1<<word
        assert event==direct
    return event

def strip(data,cut,s,lo,hi):
    """Superset of each failure event, with one common z on this speed interval.

    z = d-uP-((v-u)^2+u^2)/(2b). Given (v,z) choose the smallest
    admissible 1/b. Only the upper brake-time clamp varies with this choice,
    and increasing it preserves every violation. See derivation in the report.
    """
    (dl,dh,vl,vh,bl,bh),p,y,f=data
    assert vl<=lo<=hi<=vh and vl>2*U and dh>dl
    assert p>max(f)+T+(vh-U)/bl
    g,h=lo-U,hi-U
    q0,q1=g*g+U*U,h*h+U*U
    e=dl-U*p
    assert e>0
    left=e-q1/(2*bl)
    right=dh-U*p-q0/(2*bh)
    points={left,right}
    src=[]
    for i in BITS[cut^s]:
        a=U*(y[i]-p)
        if a<=g*T: continue
        b0=f[i]+T
        # z>g*b0, z < wP-w^2/bh+v(A_i-wT)/u. At d=dl the latter
        # inequality changes direction when we eliminate its 1/b term.
        b1=h*p+hi*(a-g*T)/U
        top=min(right,b1-g*g/bh)
        numer=2*g*g*e-q1*b1
        bot=max(left,g*b0,numer/((h*h if numer>=0 else g*g)-U*U))
        if bot>=top: continue
        points.update((bot,top))
        guards=[]
        for l in BITS[s]:
            c=U*(y[l]-p)
            time=f[l]+X
            # l can be too weak (z>high), too late (z<low), or both.
            high=g*b0+c if a>c+g*T else right
            low=h*(time-T)+a if time>b0 else left
            if high<low: continue
            if low>top or high<bot: continue
            guards.append((1<<l,low,high))
            if bot<low<top: points.add(low)
            if bot<high<top: points.add(high)
        src.append((i,bot,top,guards))
    # The true failure set is a union of intersections of strict inequalities.
    # Any finite collection holding at an endpoint persists on an adjacent
    # interval, including a one-sided interval at the box edge.
    events={}
    order=sorted(points)
    for l,r in zip(order,order[1:]):
        z=(l+r)/2
        event=0
        for i,bot,top,groups in src:
            if bot<z<top:
                protect=sum(bit for bit,a,b in groups if a<=z<=b)
                event|=BAD[i][protect]
        if event: events[event]=z
    return events

def witness(data,v,z):
    (dl,dh,vl,vh,bl,bh),p,y,f=data
    w=v-U
    q=w*w+U*U
    z=min(dh-U*p-q/(2*bh),max(dl-U*p-q/(2*bl),z))
    sigma=max(1/bh,2*(dl-U*p-z)/q)
    x=(z+U*p+q*sigma/2,v,1/sigma)
    assert dl<=x[0]<=dh and bl<=x[2]<=bh
    return x
