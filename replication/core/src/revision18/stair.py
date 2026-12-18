"""A57. Exact maximum active omissions over a continuous agreement band.
No fitted parameters or channel grid. Thresholds are inclusive on the right.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
from itertools import product
from argparse import ArgumentParser
import json,csv,io
from . import partial as check,sync
BASE=Path(__file__).resolve().parents[2]/'实验结果'/'同步台阶57'
SPEC='c92d832de2b3586c1e53347a39abadc9cb261114734ad6585d60b4dc4c611a06'
A,D,P=sync.A,sync.D,sync.P
C=119
LOW,HIGH=F(195,10000),F(205,10000)
W=sync.words(A)
def singleton(t,i):
    return frozenset(w for w in range(64) if (w&((1<<t)-1))==((1<<t)-1)^(1<<(i-1)))
def mass(event):
    return sum(W[w] for w in event)
B=mass(singleton(3,2))
assert B==F(9,38000)
assert mass(singleton(2,2))==F(15,1000)
assert D-mass(singleton(3,3))==LOW

def cut(k,slack=LOW):
    if k<=1:return F(1)
    return slack*k/(k-1)

def cap(e):
    return max(k for k in range(1,C+1) if (k-1)*e<=k*LOW)

def early():
    # Every integer competitor must be excluded or dominated throughout the band.
    ruled=covered=0
    for second,third in product(range(C+1),repeat=2):
        lo=LOW
        hi=min(HIGH,cut(second,D-F(15,1000)),cut(third,LOW-B*int(second>0)))
        if lo>hi:
            ruled+=1
            continue
        n=second+third
        assert n<=C and hi<=cut(n),(second,third,hi)
        covered+=1
    for t in (2,3):
        assert 2*mass(singleton(t,t))>=HIGH
    return dict(rejected=ruled,dominated=covered)

def late():
    # A late omission with neither protecting send is incompatible with
    # at least eleven new omissions at t=5 or t=6. Low multiplicities are trivial.
    gap=F(147,11875)
    outside=frozenset(w for w in range(64) if w&7==7 and w&16==0)
    assert mass(outside)==gap and 1-gap>HIGH
    assert gap+LOW*F(10,11)>D and gap+LOW*F(9,10)<=D
    for t in (5,6):
        new=singleton(t,t)
        assert mass(new)*11>=HIGH
        assert check.envelope(W,[new]*10+[outside|new],LOW)[0]>D
        assert check.envelope(W,[new]*11+[outside],LOW)[0]>D
    assert 2*C>=C+2*10
    bound=sync.two_percent()['late_bound']
    assert bound+HIGH<D
    return dict(needed=gap+LOW*F(10,11),sufficient=bound+HIGH)

def ranges():
    rows=[]
    for k in range(C,0,-1):
        right=min(HIGH,cut(k))
        left=max(LOW,cut(k+1)) if k<C else LOW
        if left>=right:continue
        assert cap((left+right)/2)==cap(right)==k
        assert cap(left)==(k if left==LOW else k+1)
        assert sync.agreement(D-LOW,right,k)<=D
        if k<C:assert sync.agreement(D-LOW,(left+right)/2,k+1)>D
        rows.append(dict(left=str(left),include_left=int(left==LOW),right=str(right),include_right=1,
                         left_pct=float(100*left),right_pct=float(100*right),third=k,active=2*C+k))
    assert len(rows)==100 and (rows[0]['active'],rows[-1]['active'])==(357,258)
    assert cap(F(1,50))==40 and cut(40)==F(1,50)
    assert cap(F(200001,10_000_000))==39
    for a,b in zip(rows,rows[1:]):
        assert a['right']==b['left'] and a['third']==b['third']+1
    return rows

def main():
    p=ArgumentParser()
    p.add_argument('--create',action='store_true')
    opt=p.parse_args()
    assert __debug__ and sha256((BASE/'方案.md').read_bytes()).hexdigest()==SPEC
    first=early()
    last=late()
    rows=ranges()
    f=io.StringIO()
    out=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    table=f.getvalue().encode()
    data=dict(early=first,late=last,levels=len(rows),sha256=sha256(table).hexdigest(),
              inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
                      (Path(__file__),Path(sync.__file__),Path(check.__file__),BASE/'方案.md',check.BASE/'certificate.json')})
    for path,payload in [(BASE/'ranges.csv',table),(BASE/'proof.json',(json.dumps(data,default=str,indent=2)+'\n').encode())]:
        if opt.create:
            with path.open('xb') as dest:dest.write(payload)
        if path.exists():assert payload==path.read_bytes()
    print('PASS A57',first,last,'levels',len(rows),data['sha256'])

if __name__=='__main__':main()
