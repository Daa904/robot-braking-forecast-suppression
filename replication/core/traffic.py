"""Traffic generator extended from the independent v1.7 implementation. Requires NumPy."""
from itertools import product
import numpy as np


def first(d,v,b,y):
    u=.30
    return np.clip((d-u*y-((v-u)**2+u**2)/(2*b))/(v-u),0.,d/v-v/(2*b))


def corners(box):
    yield from product(*[box[i:i+2] for i in (0,2,4)])
    yield tuple(.5*(a+b) for a,b in zip(box[::2],box[1::2]))


def calendar(n):
    assert n%8==0
    f=(np.array([2.,2.4,2.8,3.2,3.6,4.])+[.1,.1,.1,.1,.1,.01])[:,None]+.035*(1+np.arange(n)%8)
    independent=np.array([2100,2500,2900,3300,3700,4010])[:,None]+35*np.arange(1,9)
    assert np.array_equal(np.rint(1000*f[:,:8]),independent)
    assert np.allclose(f[:,:8],independent*.001,atol=1e-15,rtol=0)
    assert np.min(np.diff(independent,axis=0))==310
    return f


def generate(seed,n=8192,case=None):
    """Return visible features, then latent states, potential delays and clearance."""
    src=np.random.default_rng(seed)
    d=src.uniform(6.8,9.2,n)
    length=src.uniform(7.36,8.8,n)
    start=src.uniform(.8,3.25,n)
    stop=start+src.uniform(1.2,4.2,n)
    limit=np.where(src.random(n)<{'rare':.19,'frequent':.76}.get(case,.38),src.uniform(.15,.85,n),1.6)
    noise=(.50 if case=='noisy' else .15)*src.normal(size=(6,n))
    pos=np.zeros(n)
    speed=np.full(n,1.6)
    exit_time=np.full(n,np.nan)
    target=[]
    dt=.05
    for i in range(400):
        t=i*dt
        if i in range(40,81,8):
            pred=t+(length-pos)/1.6+1.6*(1-speed/1.6)+.06
            target.append(np.maximum(t+.06,pred+noise[len(target)])+1.2)
        wanted=np.where((start<=t)&(t<stop),limit,1.6)
        new=np.maximum(speed-dt,np.minimum(speed+dt*.8,wanted))
        step=(speed+new)*dt/2
        hit=(pos<length)&(pos+step>=length)
        if np.any(hit):
            remaining=length[hit]-pos[hit]
            v=speed[hit]
            acceleration=(new[hit]-v)/dt
            exit_time[hit]=t+2*remaining/(v+np.sqrt(np.maximum(0.,v*v+2*acceleration*remaining)))
        pos+=step
        speed=new
        if i>80 and np.isfinite(exit_time).all():
            break
    assert np.isfinite(exit_time).all()
    # Independent reliable clearance FIFO per group. Invert the sort after service.
    arrival=exit_time.reshape(-1,8)
    order=np.argsort(arrival,axis=1)
    free=np.zeros(n//8)
    release=np.empty_like(arrival)
    g=np.arange(n//8)
    for k in range(8):
        col=order[:,k]
        free=np.maximum(free,arrival[g,col])+.020
        release[g,col]=free+.060-.020
    src=np.random.default_rng([seed,9981])
    states=(d,src.uniform(1.3,1.6,n),src.uniform(.8,1.2,n))
    known=np.random.default_rng([seed,5821]).random(n)<{'seen':1.,'hidden':0.}.get(case,.5)
    box=[]
    for x,(lo,hi,h) in zip(states,[(6.8,9.2,.18),(1.3,1.6,.06),(.8,1.2,.10)],strict=True):
        if case=='wide':h*=2.
        center=np.clip(x+src.uniform(-h,h,n),lo,hi)
        box.extend((np.where(known,np.maximum(lo,center-h),lo),np.where(known,np.minimum(hi,center+h),hi)))
    prior=length/1.6+.06+2.2
    if case is not None:
        assert n%512==0
        src.exponential(.30,(6,n//8))  # unused earlier workload stream
        jitter=.09*src.random((6,n))
        rank=np.random.default_rng([seed,21499]).random((6,n//512,512))
        return (tuple(box),prior,np.array(target),rank),(states,jitter,release.ravel())
    f=calendar(n)
    # Reproduce the original random stream including the unused time cells.
    delay=np.random.default_rng([seed,6310]).uniform(0.,.09,(n//8,3200))
    arrival=f+delay[np.arange(n)//8,np.rint(f*1000).astype(np.int64)//50]
    assert np.all(arrival[:-1]<f[1:])
    return (tuple(box),prior,np.array(target),f),(states,arrival,release.ravel())
