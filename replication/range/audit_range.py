"""Portable re-derivation of all A62 scores by 64-word integration and exact arithmetic.
Standard library only. No import of the generating or scoring modules.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import Counter
from math import factorial
from hashlib import sha256
import json,zlib,csv
HERE=Path(__file__).resolve().parent
ROOT=HERE/'data' if (HERE/'data'/'manifest.json').exists() else HERE.parents[1]/'实验结果'/'区间稳健62'
N=32768
U=10**9
R=F(13,19)
E=F(93,98)
EP=[R+(E-R)*k/32 for k in range(33)]
SM=F(1,50)
LG=F(1,20)
ENDS=[(LG,F(7,10)),(LG,F(19,20)),(SM,F(19,20))]
FEE=F(3,200)
PAIR=[('Base','Tie-C'),('Quota-S','Quota-C'),('Base','Quota-C')]
KEYS=[(s,*p) for s,p in product((256,512,1024),PAIR)]
def digest(b):return sha256(b).hexdigest()
def sheet(s):
    with (ROOT/s).open(encoding='utf8') as f:return list(csv.DictReader(f))
@lru_cache(maxsize=None)
def marginal(p,a):
    # Six-bit forward recursion on the actual emission alphabet, least significant first.
    prob=[1-p,p]
    h=p*(1-a)/(1-p)
    for _ in range(5):
        n=len(prob)
        drop=[w*(a if i>=n//2 else h) for i,w in enumerate(prob)]
        prob=[x-y for x,y in zip(prob,drop)]+drop
    assert sum(prob)==1 and all(x>0 for x in prob)
    return tuple(sum(prob[j] for j in range(32) if j&g==g) for g in range(32))
def scalars(p,r):
    a=1-(1-p)*(1-r)
    factor=p*(1-a)*(r/R)**4
    return tuple(x/factor for x in marginal(p,a))
CACHE=[(scalars(SM,b),scalars(LG,a)) for a,b in zip(EP,EP[1:])]
EXACT=[tuple(x/FEE for x in marginal(p,a)) for p,a in ENDS]
for idx,(lo,hi) in enumerate(CACHE):
    assert all(hi[g]>=lo[g] for g in range(1,32))
def floor(q):return q.numerator//q.denominator
def strictly_decimal(v,k=12):
    return F(floor(v*10**k),10**k)
@lru_cache(maxsize=65536)
def vector(k):
    A,B,C=k
    if not A and not B:return (0,)*35
    def evaluate(lo,hi):
        # Upper bound all B and C terms by adding them one at a time.
        rescue=sum(map(hi.__getitem__,C),F(0))
        costs=sum(map(hi.__getitem__,B),F(0))
        pos=max([F(0),*[lo[g]-rescue for g in A]])
        return pos-costs
    fee=EXACT[0]
    assert max(sum(fee[g] for g in A+C),sum(fee[g] for g in B+C))<=2
    base,high,alt=[evaluate(h,h) for h in EXACT]
    data=[evaluate(*v) for v in CACHE]+[base,-high,max(-base,-alt)]
    assert all(-2<=u<=2 for u in data)
    return tuple(floor(z*U) for z in data)
def measurements():
    # Group repetitions of the same pair of event lists, then integrate once.
    h=json.loads((ROOT/'hashes.json').read_bytes())
    m=(ROOT/'manifest.json').read_bytes()
    spec=json.loads(m)
    assert len(h)==256 and spec['spec']==digest((ROOT/'方案.md').read_bytes())
    assert (spec['start'],spec['step'],spec['jobs'])==(20000000339,200003,N)
    groups={k:Counter() for k in KEYS}
    stats={s:[0,0,0,0] for s in (256,512,1024)}
    i=0
    for j,hashcode in enumerate(h):
        b=(ROOT/f'blocks/{j:03d}.z').read_bytes()
        assert digest(b)==hashcode
        mark,index,batches=json.loads(zlib.decompress(b))
        assert index==j and mark==digest(m) and len(batches)==128
        for root,fp,trial in batches:
            assert len(fp)==64 and root==20000000339+i*200003
            i+=1
            for size,data in zip((256,512,1024),trial,strict=True):
                for row in data[2:]:
                    assert row[2]>=row[1]>=0
                    for a,b in enumerate(row[:3]+[row[2]>row[1]]):stats[size][a]+=b
                for t,items in enumerate(zip(data[2][3],data[3][3],strict=True)):
                    key=tuple(sorted(tuple(tuple(l) for l in row) for row in items))
                    assert all(1<=r<=31 for cell in key for ids in cell for r in ids)
                    groups[size,*PAIR[t]][key]+=1
    for row in sheet('counts.csv'):
        size=int(row['robots'])
        assert [int(row[z]) for z in ['forecasts','base_fee_sum','quota_fee_sum','quota_more']]==stats[size]
    assert i==N and all(sum(v.values())==N for v in groups.values())
    print('PASS all compressed blocks and 3 count tables',flush=True)
    return groups
def validate():
    assert sum(F(9**j,factorial(j)) for j in range(30))>20*315
    pairs=measurements()
    e=sheet('endpoints.csv')
    summary=sheet('summary.csv')
    assert len(e)==315 and len(summary)==9
    for j,k in enumerate(KEYS):
        s=[0]*35
        r=[0]*35
        for (x,y),rep in pairs[k].items():
            for i,(a,b) in enumerate(zip(vector(x),vector(y))):
                s[i]+=rep*(a+b)
                r[i]+=rep*(a+b)**2
        tested=[]
        for i,row in enumerate(e[35*j:35*j+35]):
            assert (int(row['robots']),row['first'],row['second'])==k
            assert int(row['index'])==i and int(row['sign'])==(1 if i<=32 else -1)
            assert int(row['zsum'])==s[i] and int(row['zsquare'])==r[i]
            # Derive lower bound as a single fraction.
            lower=F(8*U*s[i]-r[i]-576*U*U,16*U*U*N)
            assert F(int(row['lower_num']),int(row['lower_den']))==lower
            assert F(row['mean_down'])==strictly_decimal(F(s[i],2*U*N))
            assert F(row['second_down'])==strictly_decimal(F(r[i],4*U*U*N))
            if i<32:
                x,z=EP[i:i+2]
                candidates=[x,z]+([F(4,5)] if x<=F(4,5)<=z else [])
                bound=min(100*p*(1-p)*(1-v)*(v/R)**4*lower for p in (LG,SM) for v in candidates)
            else:bound=F(3,2)*lower
            assert F(row['lower_pp'])==strictly_decimal(bound)
            tested.append(bound)
        top=summary[j]
        assert (int(top['robots']),top['first'],top['second'])==k
        assert int(top['positive_bands'])==sum(x>0 for x in tested[:32])
        assert int(top['uniform_certified'])==int(min(tested[:32])>0)
        assert F(top['uniform_lower_pp'])==strictly_decimal(min(tested[:32]))
        assert int(top['minimum_band'])==tested.index(min(tested[:32]))
        for i,column,sign in [(32,'design',1),(33,'persistent',-1),(34,'adaptive',-1)]:
            assert F(top[column+'_mean_pp'])==strictly_decimal(F(sign*3*s[i],4*U*N))
            assert F(top[column+('_lower_pp' if sign>0 else '_upper_pp')])==sign*strictly_decimal(tested[i])
    print('PASS 315 limits, 9 summaries, 64-word recursions, 31 guard sets, normalized rounding, 32 closed bands')
    print('PASS signed marginal scores via independent exact-arithmetic routines',vector.cache_info())
if __name__=='__main__':
    if not __debug__:raise ValueError('Use assertions')
    validate()
