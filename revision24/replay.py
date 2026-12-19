"""Rebuild F and its comparators from the existing traffic generator and causal selector.

The outcome code uses a lookup for all subsets of successful messages. It does
not use the archived branch-risk arrays or revision23's activation routine.
"""
import os
import json
import hashlib
from pathlib import Path
import sys
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'replication'/'core'))
import numpy as np
import replicate as r

N=8192
SCALE=1211
COST=np.array([i.bit_count() for i in range(64)],dtype=np.int64)
def read(name):
    return json.loads((HERE/'results'/name).read_bytes())
def channel():
    p=F(1,20)
    a=F(7,10)
    q=p*(1-a)/(1-p)
    masses=[]
    for w in range(64):
        prob=p if w&1 else 1-p
        for j in range(1,6):
            cond=a if w>>(j-1)&1 else q
            prob*=cond if w>>j&1 else 1-cond
        unit=prob*260642000000
        assert unit.denominator==1
        masses.append(int(unit))
    assert tuple(masses)==r.cert.MASS
    return np.array(masses,dtype=np.int64)
WEIGHT=channel()
DEN=int(WEIGHT.sum())
assert DEN==260642000000 and DEN*N*SCALE<2**63
FULL=np.arange(63,-1,-1,dtype=np.uint8)[:,None]

def check_record(job):
    name,batch=job
    vis,hidden=r.sim.generate(batch['seed'])
    ent=r.old.entries(vis)
    tab,_=r.schedules(vis,ent,True)
    assert hashlib.sha256(tab.tobytes()).hexdigest()==batch['masks']
    _,_,H,X,Y,labels,*mins=tab.T
    a,b,c,labels=[v.astype(np.int64) for v in (COST[H],COST[X],COST[Y],labels)]
    sums={'H':int(a.sum()),'H2':int(b.sum()),'H3':int(c.sum()),
          'R7':int((2*a+2*b+3*c).sum()),'L7':int(((5-labels)*a+2*b+labels*c).sum())}
    if name=='dev':
        assert all(batch[k]==v for k,v in sums.items())
        return None
    lo=mins[-1].astype(np.int64)
    assert int(lo.sum())==batch['min_sends'] and int((lo>0).sum())==batch['positive']
    _,prior,targets,_=vis
    (d,v,brake),arrival,clear=hidden
    assert arrival.shape==targets.shape==(6,N)
    def onset(t):
        return np.clip((d-.3*t-((v-.3)**2+.3**2)/(2*brake))/(v-.3),0.,d/v-v/(2*brake))
    at=np.maximum(arrival,onset(targets))
    lookup=np.empty((64,N))
    lookup[0]=np.minimum(clear,onset(prior))
    for s in range(1,64):
        latest=s.bit_length()-1
        lookup[s]=np.minimum(lookup[s^(1<<latest)],at[latest])
    full=np.sum((targets>prior)*((1<<np.arange(6))[:,None]),axis=0).astype(np.uint8)
    col=np.arange(N)
    first=lambda m:lookup[FULL&m,col]
    ref=first(full)
    base={}
    for key,m in [('A',full),('H',H),('H2',X),('H3',Y)]:
        delta=first(m)-ref
        assert np.min(delta)>=0 and np.min(np.abs(delta-.020))>1.e-9
        risk=WEIGHT@(delta>.020).astype(np.int64)
        assert int(risk.max())*100<=3*DEN
        base[key]=(COST[m],risk)
    scores={}
    for key in base:
        cost,risk=base[key]
        scores[key]=(SCALE*cost,SCALE*risk,SCALE*risk)
    h,x,y=[base[k] for k in ('H','H2','H3')]
    # Integrate all seven labels. Compute F by mixing R and H after evaluation.
    for rule in ['R','L']:
        k=np.full_like(labels,3) if rule=='R' else labels
        a0,b0=[173*((5-k)*h[j]+2*x[j]+k*y[j]) for j in (0,1)]
        peak=SCALE*np.maximum(np.maximum(x[1],h[1]),np.where(k>0,y[1],0))
        scores[rule]=a0,b0,peak
    f=[]
    for j in (0,1):
        num=71*scores['R'][j]+102*scores['H'][j]
        assert not np.any(num%173)
        f.append(num//173)
    scores['F']=(*f,scores['R'][2])
    for key,(cost,risk,worst) in scores.items():
        vec=dict(sent=int(cost.sum()),mass=int(risk.sum()),peak=int(risk.max()),
            over=int((100*risk>3*DEN*SCALE).sum()),branch_over=int((100*worst>3*DEN*SCALE).sum()),
            branch_peak=int(worst.max()),matches=int(((lo>0)&(cost==SCALE*lo)).sum()),
            max_ratio_60=int(np.max(np.where(lo,60*cost//np.maximum(1,lo),0))),
            zero_sends=int(cost[lo==0].sum()))
        assert vec==batch['outcome'][key],(name,batch['seed'],key,vec)
    for j,metric in enumerate(('cost','risk')):
        delta=scores['F'][j]-scores['L'][j]
        for sign,label in ((1,'above'),(-1,'below')):
            assert int((sign*delta>0).sum())==batch['paired']['F_'+metric+'_'+label+'_L']
    return int((targets>19).sum()),float(targets.max())

def run(jobs=1):
    dev=read('fixed-dev.json')
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        def replay(which,batches):
            res=list(pool.map(check_record,[(which,row) for row in batches]))
            print('PASS',which,len(res),'batches x',N,'approaches',flush=True)
            return res
        replay('dev',dev['batches'])
        old=replay('history',read('fixed-history-rows.json'))
        assert sum(r[0] for r in old)==0 and max(r[1] for r in old)==read('numbers.json')['target_range']['largest']['maximum_s']
        replay('fresh',read('fixed-fresh-rows.json'))
    print('PASS all erasure words, paired counts, risk, peak, positive minima and zero-cost prefixes')
if __name__=='__main__':
    assert __debug__,'Run without -O'
    run()
