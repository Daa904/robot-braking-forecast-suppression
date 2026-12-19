"""Explore bit errors. Draw paired flips and integrate them out by count recursion."""
from common import *
from math import prod,comb,fsum
from itertools import product
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(CORE.parent/'fresh'))
import independent as a
rates=(0,10,25,50,75,100)

def survival(good,preferred,k):
    """Expected product of no-event probabilities on selected omissions."""
    n=len(good)
    if k==0:return 1.
    if k==n:return prod(good)
    f=[1.]+[0.]*k
    for q,p in zip(good,preferred,strict=True):
        for j in range(k,0,-1):f[j]=(1. if j==k else 1-p)*f[j]+p*q*f[j-1]
        f[0]*=1-p
    m=n-k
    r=[1.]+[0.]*(m+1)
    for q,p in zip(reversed(good),reversed(preferred),strict=True):
        r[m+1]=q*(r[m+1]+(1-p)*r[m])
        for j in range(m,0,-1):r[j]=p*q*r[j]+(1-p)*r[j-1]
        r[0]*=p*q
    return f[k]+r[-1]

def test():
    rng=np.random.default_rng(813)
    count=0
    for n in range(1,11):
        q=rng.random(n)
        for p in [rng.random(n),rng.integers(0,2,n),np.full(n,.5)]:
            for k in range(n+1):
                brute=fsum(prod(p[i] if b else 1-p[i] for i,b in enumerate(bits))*
                        prod(q[i] for i in sorted(range(n),key=lambda i:-bits[i])[:k]) for bits in product((0,1),repeat=n))
                assert abs(brute-survival(q,p,k))<2e-14
                count+=1
    print('PASS exhaustive boundary ties',count,flush=True)

def run(i):
    seed=17300000533+200003*i
    ref=load(CORE.parent/'fresh'/'batches'/f'{i:04d}.json')['tests']['std1024']
    inputs=a.scene(seed,'std1024')
    vis,hidden,y,admitted,slots=a.group(inputs,512)
    assert ref['raw']==inputs[-1] and ref['grants']==digest(admitted)
    box,p,goals,f=vis
    ent=old.entries((box,p,y,f))
    previous=np.dot(old.BIT,admitted)&np.array([t[1]&31 for t in ent],dtype=np.uint8)
    mid=tuple((l+r)/2 for l,r in zip(box[::2],box[1::2]))
    mark=np.minimum(sim.first(*mid,p),y[5]-1.14)<=np.maximum(f[5]+.045,sim.first(*mid,y[5]))+.02
    tickets=np.random.default_rng([seed,5317]).random((2,512))
    unif=np.random.default_rng([seed,23063]).random((2,512))
    # The scorer sees the latent variables. Every choice below uses only the
    # fixed fees, marks, indices and auxiliary draws.
    z,cap=rep.points(vis,hidden)
    full=old.activation(z,cap,np.dot(old.BIT,admitted))
    off=old.activation(z,cap,previous)
    assert not rep.event(old.activation(z,cap,previous|(admitted[5].astype(np.uint8)*32))-full).any()
    risks=cert.MASS@rep.event(off-full).astype(np.int64)/cert.DEN
    result=[]
    for j in range(2):
        base=512*j
        active=set()
        fees={}
        for l in np.flatnonzero(admitted[5,base:base+512]).tolist():
            c=base+l
            rec=ent[c]
            fees[l]=0
            if rec[1]&32:
                active.add(l)
                guard=int(previous[c])&rec[7]
                fees[l]=rep.bm.tariff(cert.BAD[5][guard])
        quiet={l for l in fees if l not in active or mark[base+l]}
        shuffle=rep.scramble(fees,active,quiet,tickets[j])
        omit=rep.pick_last(fees,'Base',quiet)
        cnt=len(omit)
        bill=sum(fees[l] for l in omit)
        prefix=int(old.POP[previous[base:base+512]].sum())
        sent=prefix+len(fees)-cnt
        good={l:1-float(risks[base+l]) for l in fees}
        def score(mask,tag=None):
            assert len(mask)==cnt and sum(fees[l] for l in mask)==bill<=rep.bm.CAP
            risk=1.-prod(good[l] for l in sorted(mask))
            if tag:
                data=ref['rows'][j]['Last'][tag]
                assert [sent,bill]==data[:2] and abs(data[3]-risk)<2e-14
            return risk
        record=dict(batch=i,group=j,sent=sent,bill=bill,base=score(omit,'Base'),shuffle=score(rep.pick_last(fees,'Tie',shuffle),'Tie-S'))
        if 0<cnt<len(fees):
            cutoff=max(fees[l] for l in omit)
            fixed=[l for l in omit if fees[l]<cutoff]
            tie=sorted(l for l in fees if fees[l]==cutoff)
            k=cnt-len(fixed)
            if k<len(tie):assert all(l in active for l in tie)
        else:fixed,tie,k=sorted(omit),[],0
        record.update(tie=len(tie),k=k)
        low=prod(good[l] for l in fixed)
        for level in rates:
            e=level/100
            marked=quiet.symmetric_difference({l for l in active if unif[j,l]<e})
            mask=rep.pick_last(fees,'Tie',marked)
            observed=score(mask,'Tie-C' if not level else None)
            prob=[1-e if l in quiet else e for l in tie]
            expected=1-low*survival([good[l] for l in tie],prob,k)
            if level in (0,100):assert abs(observed-expected)<2e-14
            record[f'replay_{level}']=observed
            record[f'mean_{level}']=expected
        result.append(record)
    return result

def main(out,jobs):
    test()
    with ProcessPoolExecutor(jobs) as pool:rows=[r for pair in pool.map(run,range(1024),chunksize=8) for r in pair]
    assert sum(r['sent'] for r in rows)==997749
    output=[]
    for key in ['base','shuffle']+[f'{t}_{k}' for k in rates for t in ('replay','mean')]:
        delta=[row['base']-row[key] for row in rows]
        item=dict(rule=key,groups=len(rows),risk_pct=fsum(row[key] for row in rows)*100/len(rows),
           gain_pp=fsum(delta)*100/len(rows),better=sum(v>1e-14 for v in delta),worse=sum(v< -1e-14 for v in delta))
        output.append(item)
        print(item,flush=True)
    putcsv(out/'bit-groups.csv',rows)
    putcsv(out/'bit-sweep.csv',output)
if __name__=='__main__':main(Path(sys.argv[1]),int(sys.argv[2]))
