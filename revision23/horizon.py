"""Exact rational checks of the spacing formula and repeated-target witnesses."""
from fractions import Fraction as F
from math import prod,comb
from itertools import combinations
import csv,sys
from pathlib import Path

def r(p,a,g):return p+(1-p)*((a-p)/(1-p))**g
def lower(n,k,p,a):
    if k==1:return 1-p
    if k==2:return p*(1-a)
    h,t=divmod(n-2,k-2)
    return p*(1-a)*r(p,a,h)**(k-2-t)*r(p,a,h+1)**t
def upper(n,k,p,a):return p*(a**(k-1)-a**(n-1))
def law(n,p,a):
    enter=p*(1-a)/(1-p)
    trans=((1-enter,enter),(1-a,a))
    weights=[]
    for w in range(1<<n):
        bits=[(w>>j)&1 for j in range(n)]
        weights.append((p if bits[0] else 1-p)*prod(trans[i][j] for i,j in zip(bits,bits[1:])))
    assert sum(weights)==1
    return weights
def exact(n,p,a):
    # Superset sums over word probabilities are independent of the gap factorization.
    weights=law(n,p,a)
    q=weights.copy()
    for i in range(n):
        for m in range(1<<n):
            if not m&(1<<i):q[m]+=q[m|(1<<i)]
    by_size=[[] for _ in range(n+1)]
    force=[[] for _ in range(n+1)]
    for m,v in enumerate(q):
        by_size[m.bit_count()].append(v)
        for i in range(m.bit_length(),n):
            force[m.bit_count()].append(v-q[m|(1<<i)])
    for k in range(1,n+1):
        assert max(by_size[k])-q[-1]==upper(n,k,p,a)
        assert min(min(v) for v in force[:k])==lower(n,k,p,a)
        witness=sum(w for j,w in enumerate(weights[:-1]) if j%(1<<k)==(1<<k)-1)
        assert witness==upper(n,k,p,a)
    return n
def interval(n,k):
    p=F(1,20)
    lo,hi=F(7,10),F(19,20)
    def sign(x):return k-1-(n-1)*x**(n-k)
    if sign(lo)<=0:hi=lo
    elif sign(hi)>=0:lo=hi
    else:
        for _ in range(96):
            mid=(lo+hi)/2
            if sign(mid)>0:lo=mid
            else:hi=mid
    low=max(upper(n,k,p,lo),upper(n,k,p,hi))
    high=p*(hi**(k-1)-lo**(n-1))
    assert 0<=high-low<F(1,10**25)
    return lo,hi,low,high
def main(out):
    cases=sum(exact(n,p,a) for n in range(1,13) for p,a in
      [(F(1,20),F(7,10)),(F(1,50),F(19,20)),(F(1,10),F(1,10)),(F(1,3),F(2,3)),(F(1,20),F(1))])
    print('PASS lower and upper sharpness for',cases,'law/horizon/rank combinations')
    rows=[]
    for n in (4,6,7,8):
        for k in [2,3]:
            p,a=F(1,20),F(7,10)
            lo,hi,u,v=interval(n,k)
            assert (u>F(3,100))==(n==8 and k==2)
            row=dict(n=n,k=k,U_design_pct=float(100*upper(n,k,p,a)),L_design_pct=float(100*lower(n,k,p,a)),
              maximizing_alpha=float(lo),U_rect_pct=float(100*u),lower=str(u),upper=str(v))
            print(n,k,row['U_design_pct'],row['L_design_pct'],row['maximizing_alpha'],row['U_rect_pct'])
            rows.append(row)
    with out.open('x',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
if __name__=='__main__':main(Path(sys.argv[1]))
