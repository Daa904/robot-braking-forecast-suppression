"""Six-slot decisions. Inputs to select() are visible to the causal sender."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
import numpy as np
import scene
from demo import BITSETS as BITS,BAD,law
import geometry
import strips as r

wt,DEN=law()
WT=np.array(wt,dtype=np.int64)
MAXIMUM=DEN*3//100
Q=np.array([sum(x for w,x in enumerate(wt) if (w&mask)==mask) for mask in range(64)],dtype=np.int64)
BIT=np.array([1<<j for j in range(6)],dtype=np.uint8)
POP=np.array([x.bit_count() for x in range(64)],dtype=np.uint8)
LIVE=(np.arange(64,dtype=np.uint8)[:,None]&BIT)==0
THRESHOLD=.02+1e-9
UNIT=9*DEN
SUBSETS=[sorted([z for z in range(64) if z&i==z],key=lambda z:(z.bit_count(),z)) for i in range(64)]
PASS=[[int(a)-int(Q[k|i])<=MAXIMUM for i in range(64)] for k,a in enumerate(Q)]


def entries(vis):
    box,p,y,f=vis
    cols=map(geometry.scaled,(*box,p,*y,*f))
    return [geometry.row(values,True) for values in zip(*cols,strict=True)]


@lru_cache(None)
def passes(event):
    return sum(v for w,v in enumerate(wt) if (event>>w)&1)<=MAXIMUM


def initial(active,protect):
    """G, C and J. Slot indices below are zero based, with j=4 one based."""
    masks=[]
    for policy in 'GCJ':
        s=o=0
        for i in BITS[active]:
            bit=1<<i
            prior=protect[i]&s
            if policy=='G':
                send=prior.bit_count()<2
            elif policy=='J' and (i<3 or (i==3 and s.bit_count()>=2)):
                send=not prior
            else:
                trial=o|bit
                send=any(not PASS[protect[t]&s&((1<<t)-1)][trial] for t in BITS[trial])
            if send:s|=bit
            else:o|=bit
        masks.append(s)
    return masks


def fast(active,timed,cut,s):
    omitted=active&cut&~s
    event=0
    joint=True
    for i in BITS[omitted]:
        g=timed[i]&s
        if not g:return False
        joint &= PASS[g][omitted]
        event|=BAD[i][g]
    return joint or passes(event)


def possible(active,full,cut,s):
    # Necessity check without using the actual state or any later target.
    for erased in SUBSETS[s]:
        uncovered=sum(1<<i for i in BITS[active&cut&~s] if not full[i]&(s^erased))
        if not PASS[erased][uncovered]:return False
    return True


def data_prefix(vis,i,cut):
    box,p,y,f=vis
    prior=float(p[i])
    targets=tuple(float(y[j,i]) if cut>>j&1 else prior for j in range(6))
    return r.inputs((tuple(float(x[i]) for x in box),prior,targets,tuple(map(float,f[:,i]))))


# BEGIN extracted rational bisection from successor.py
def split(data,cut,s,counter,mode,validate=False):
    """Exact rational gates. The online budget does not depend on offline work."""
    (_,_,lo,hi,_,_)=data[0]
    max_nodes,max_level=(240,26) if mode=='online' else (16383,48)
    stack=[(lo,hi,0)]
    counter[mode+'_calls']+=1
    visited=0
    maybe=False
    result=1
    while stack:
        if visited>=max_nodes:
            maybe=True
            break
        x,y,depth=stack.pop()
        visited+=1
        events=r.strip(data,cut,s,x,y)
        bad=[(event,value) for event,value in events.items() if not passes(event)]
        if not bad: continue
        mid=(x+y)/2
        for event,z in bad:
            for v in (mid,x,y):
                state=r.witness(data,v,z)
                actual=r.true_event(data,cut,s,state,verify=validate)
                # The speed-strip coordinate may have been projected onto
                # the attainable distance interval at this one speed.
                if actual&~event:
                    d,_,b=state
                    z0=d-r.U*data[1]-((v-r.U)**2+r.U**2)/(2*b)
                    assert z0!=z and any(not(actual&~outer) for outer in events)
                if not passes(actual): result=-1; break
            if result==-1: break
        if result==-1: break
        if depth>=max_level:
            maybe=True
        else:
            stack.extend([(x,mid,depth+1),(mid,y,depth+1)])
    if maybe and result>0: result=0
    counter[mode+'_max_strips']=max(counter[mode+'_max_strips'],visited)
    counter[mode+'_strips']+=visited
    counter[mode+{0:'_undecided',1:'_allowed',-1:'_rejected'}[result]]+=1
    return result

# END extracted rational bisection


def select(vis,ent):
    counts=Counter()
    masks=np.empty((5,len(ent)),dtype=np.uint8)
    for row,item in enumerate(ent):
        rise,active=item[:2]
        full,timed=item[2:8],item[8:14]
        g,c,j=initial(active,full)
        branches=[]
        for exact in (False,True):
            sent=j&15
            for l in (4,5):
                bit=1<<l
                cut=2*bit-1
                if (active&bit)==0 or fast(active,timed,cut,sent):continue
                if exact and possible(active,full,cut,sent):
                    if split(data_prefix(vis,row,cut),cut,sent,counts,'online')==1:continue
                sent|=bit
            branches.append(sent)
        masks[:,row]=(g,c,j,*branches)
        assert all(x&rise==x for x in [g,c,j,*branches])
    return masks,counts


def minimum(vis,i,item,choices):
    """Smallest six-slot count certified on every truncation. Return None if unresolved."""
    rise,active=item[:2]
    full,timed=item[2:8],item[8:14]
    @lru_cache(None)
    def admissible(cut,s):
        if fast(active,timed,cut,s):return 1
        if not possible(active,full,cut,s):return -1
        return split(data_prefix(vis,i,cut),cut,s,Counter(),'offline')
    j=int(choices[2])
    # Use prefix theorem to bound the search. Zero/singleton paths remain exact.
    lo=(j&15).bit_count()
    lo=max(lo,min(j.bit_count(),2))
    hi=min(int(m).bit_count() for m in choices)
    assert lo<=hi
    if hi==lo:return hi
    unresolved=hi
    for m in SUBSETS[rise]:
        k=m.bit_count()
        if k<lo:continue
        if k>=hi:break
        result=1
        for l in BITS[active&~m]:
            cut=(2<<l)-1
            result=min(result,admissible(cut,m&cut))
            if result<0:break
        if result==1:return k if k<=unresolved else None
        if result==0:unresolved=min(unresolved,k)
    return hi if hi==unresolved else None


def activation(z,cap,mask):
    ans=np.broadcast_to(cap,(64,len(cap))).copy()
    for j,bit in enumerate(BIT):
        np.minimum(ans,z[j],where=(mask&bit!=0)&LIVE[:,j,None],out=ans)
    return ans


def score(vis,masks):
    """Independent implementation using every loss word rather than S18."""
    box,p,y,f=vis
    out=np.zeros((2,*masks.shape),dtype=np.int64)
    for idx,slot in enumerate((4,5)):
        bit=1<<slot
        cut=2*bit-1
        seen=masks&cut
        arms,rows=np.nonzero((seen&bit==0)&(seen!=0)&(y[slot]>p))
        if not len(rows):continue
        masks0=seen[arms,rows]
        rises=(BIT[:,None]*(y[:,rows]>p[rows])).sum(0,dtype=np.uint8)&cut
        for x in scene.corners([a[rows] for a in box]):
            z=np.maximum(f[:,rows]+.045,scene.first(*x,y[:,rows]))
            cap=scene.first(*x,p[rows])
            baseline=activation(z,cap,rises)
            before=activation(z,cap,masks0)
            after=np.where(LIVE[:,slot,None],np.minimum(before,z[slot]),before)
            cured=(before>baseline+THRESHOLD)&(after<=baseline+THRESHOLD)
            out[idx,arms,rows]+=WT@cured
    return out


def extra(mask,sc,fee,last_only):
    fifth=np.zeros(len(mask),dtype=bool) if last_only else sc[0]>fee
    sixth=(~fifth)&(sc[1]>fee)
    added=fifth.astype(np.uint8)*16+sixth.astype(np.uint8)*32
    assert not np.any((mask==0)&(added!=0)) and not np.any(mask&added)
    return mask|added
