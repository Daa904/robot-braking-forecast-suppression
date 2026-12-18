"""Independent A58 check. Integer Markov numerators, dual constraints over all r,
and exhaustive extra-send allocations for four capacities on the first descent.
No imports from the analytical generator.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from argparse import ArgumentParser
from itertools import product
from math import comb
from collections import Counter
import csv,json
HERE=Path(__file__).resolve().parent
ROOT=HERE if (HERE/'protocol.md').exists() else HERE.parents[1]/'实验结果'/'容量全段58'
def load(f):
    with f.open(encoding='utf8',newline='') as fp:return list(csv.DictReader(fp))
def words(a):
    # True = delivered, unlike the erasure bit representation in capacity.py.
    u,v=a.numerator,a.denominator
    tr=[[19*u,19*(v-u)],[v-u,18*v+u]]
    wts={}
    for z in product([0,1],repeat=6):
        n=[1,19][z[0]]
        for x,y in zip(z,z[1:]):n*=tr[x][y]
        wts[tuple(i+1 for i,b in enumerate(z) if b)]=n
    assert sum(wts.values())==20*(19*v)**5
    return wts
def counts(C,N):
    if N<=3*C:
        return {frozenset([1,2,4]):N-2*C,frozenset([1,2,3,4]):3*C-N}
    a,t=divmod(4*C-N,4)
    # Hand out the extra transmissions one at a time starting at 6.
    sizes=[a+int(i<t) for i in range(4)]
    result={frozenset([1,3]):C-sum(sizes)}
    for slot,n in zip([6,5,4,2],sizes):
        result[frozenset([1,3,slot])]=n
    return result
def direct(w,c,n,t):
    plans=counts(c,n)
    assert sum(plans.values())==c
    assert sum((6-len(tx))*m for tx,m in plans.items())==n
    terms=Counter()
    for ok,p in w.items():
        ok=set(j for j in ok if j<=t)
        invalid=sum(m for tx,m in plans.items() if ok and tx.isdisjoint(ok))
        terms[invalid]+=p
    # Invert all hyperplanes of S46 for the largest allowable e.
    denom=sum(w.values())
    margin=3*denom-100*(denom-terms[0])
    assert margin>=0
    limits=[]
    for r in range(1,c+1):
        shift=margin*r-100*sum((k-r)*p for k,p in terms.items() if k>r)
        if r==1 and shift>=0:return F(1)
        if r>=2:limits.append(F(shift,100*denom*(r-1)))
    return max(limits)
def data():
    grid=load(ROOT/'breakpoints.csv')
    assert len(grid)==496
    notes={}
    for c in (119,123,125):
        items=[r for r in grid if int(r['capacity'])==c]
        prev=F(0)
        for row in items:
            n=int(row['active'])
            l,r=map(F,(row['upper_lo'],row['upper_hi']))
            b=(F(row['root_low'])+F(row['root_high']))/2
            assert prev<l<=r
            prev=r
            # Use the two endpoints, two outer checks and algebraic witness.
            for a in (F('0.70'),F('0.75'),F('0.80'),F('0.95'),b):
                w=words(a)
                maximum=min(direct(w,c,n,t) for t in range(1,7))
                assert maximum>=l
                if a==b and r<F('0.0205'):assert maximum<=r,(n,a,maximum,l,r)
        assert prev==F('0.0205')
        notes[c]=len(items)
    if (ROOT/'a57.csv').exists():s=ROOT/'a57.csv'
    else:s=ROOT.parent/'同步台阶57'/'ranges.csv'
    legacy=load(s)
    assert len(legacy)==100
    comparison=grid[62:162]
    assert all(a['active']==b['active'] and F(a['upper_hi'])==F(b['right']) and
               b['include_right']=='1' for a,b in zip(comparison,legacy,strict=True))
    s=ROOT/'a55.json' if (ROOT/'a55.json').exists() else ROOT.parent/'同步边界55'/'certificate.json'
    b0,b1=map(F,json.loads(s.read_bytes())['thresholds']['agreement'])
    assert F(grid[0]['upper_lo'])<b1 and F(grid[0]['upper_hi'])>b0
    return dict(sizes=notes,cap_checks=30*len(grid),old_breakpoints=len(legacy),
                local_program=sha256(Path(__file__).read_bytes()).hexdigest())

def exhaustive(C,N,alpha):
    # Direct integer optimization of the residual fill for every distribution
    # of 4C-N optional late/early guards over four slot types.
    w=words(alpha)
    remaining=4*C-N
    vals={sum(1<<[2,4,5,6].index(x) for x in ok):p for ok,p in w.items()
            if ok and 1 not in ok and 3 not in ok}
    un=sum(vals.values())
    den=sum(w.values())
    margin=3*den-100*un
    assert margin>0 and len(vals)==15
    # The denominator for the optimal disagreement limit can be inferred
    # from the dual at a positive multiplicity. Quantities below are exact.
    best_a,best_b,ways,visited=0,1,0,0
    example=None
    for x in range(remaining+1):
        for y in range(remaining-x+1):
            for z in range(remaining-x-y+1):
                q=remaining-x-y-z
                total=[0,x,y,x+y,z,z+x,z+y,z+x+y]
                total+= [k+q for k in total]
                # Optimize the dual linear-fractional function interval by interval.
                high_mass=0
                high_cnt=0
                i,j=0,1
                for t in sorted(vals,key=total.__getitem__):
                    r=C-total[t]
                    if r>1:
                        a=r*(margin+100*high_mass)-100*high_cnt
                        b=r-1
                        if a*j>b*i:i,j=a,b
                    high_mass+=vals[t]
                    high_cnt+=r*vals[t]
                assert 100*(high_cnt-high_mass)>margin
                if i*best_b>j*best_a:best_a,best_b,ways,example=i,j,1,(x,y,z,q)
                elif i*best_b==j*best_a:ways+=1
                visited+=1
    assert visited==comb(remaining+3,3)
    value=F(best_a,100*den*best_b)
    assert value==direct(w,C,N,6),(C,N,example,ways)
    return dict(active=N,checked=visited,tied=ways,one_optimum=example,upper_pct=float(value*100))
def main(create):
    tests=data()
    tests['extra_trials']=[exhaustive(119,n,F(293,400)) for n in (358,384,445,473)]
    checked=sum(k['checked'] for k in tests['extra_trials'])
    out=(json.dumps(tests,indent=2,ensure_ascii=False)+'\n').encode()
    f=ROOT/'audit.json'
    if create:
        with f.open('xb') as stream:stream.write(out)
    assert f.read_bytes()==out
    print('PASS',tests['cap_checks'],'prefix limits on 496 levels, A55, A57 and',checked,'allocations at alpha=.7325')
    print(tests['extra_trials'])
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--create',action='store_true')
    main(p.parse_args().create)
