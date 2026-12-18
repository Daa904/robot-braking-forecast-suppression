"""A37. Test a small set of implications without the 64-word oracle in A34."""
from itertools import permutations,product,combinations
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import argparse,json

OUT=Path(__file__).resolve().parents[2]/'实验结果'/'手证37'
EDGES=(1,2,4,8,16,32)
LIMIT=((3,4,3),(2,4,4),(5,2,4),(2,4,4),(4,3,3),(4,4,2),(4,3,3))

def parse():
    # Alternative generator: pick cuts independently, then drop non-ordered pairs.
    sig=set()
    valid=0
    for r in permutations(range(1,7)):
        preds=[tuple(j for j in range(i) if r[j]>r[i]) for i in range(6)]
        edges=[[sum(1<<j for j in range(i) if r[j]>=k) if k else -1 for k in range(v+1)]
               for i,v in enumerate(r)]
        for cut in product(*(range(v+1) for v in r)):
            if any(cut[i]>cut[j] for i,p in enumerate(preds) for j in p):
                continue
            valid+=1
            sig.add((tuple(row[k] for row,k in zip(edges,cut)),r[2]>=cut[1]))
    assert valid==1087545 and len(sig)==18515
    return sorted(sig)

def necessary(g,i):
    # i zero-based. Either two guards or one of its two immediate predecessors.
    return bool(g&(3<<i>>2)) or g.bit_count()>=2

def wins(P,T):
    return all(x<0 or (1<<i)&T or necessary(x&T,i) for i,x in enumerate(P))

@lru_cache(None)
def sufficient(P,sent):
    miss=[(i,p&sent) for i,p in enumerate(P) if p>=0 and not (1<<i)&sent]
    if not miss:return True
    # Two omitted items each protected by the immediately preceding transmission.
    if len(miss)<=2 and all((q<<1)&(1<<i) for i,q in miss):return True
    common=63
    for i,q in miss:
        common&=q
    # The same two guards, or the same single guard up to two positions back.
    return common.bit_count()>1 or bool(common&(3<<miss[-1][0]>>2))

@lru_cache(None)
def cost(P,b,T,k):
    states={0}
    for i,x in enumerate(P):
        if x<0:continue
        bit=1<<i
        update=set()
        for s in states:
            special=(i+1==k and s.bit_count()==1 and (k==2 or b))
            if special or not necessary(s&x,i):
                update.add(s|bit)
            else:
                update.add(s)
                if T&((bit<<1)-1)&~s and not sufficient(P[:i+1],s):
                    update.add(s|bit)
        states=update
    return max(s.bit_count() for s in states)

def prove():
    p,a=F(1,20),F(7,10)
    assert p*(1-a*a)<F(3,100) and 2*p*(1-a)==F(3,100)
    assert p*(1-p)*(1-((a-p)/(1-p))**3)>F(3,100)
    assert p*(1-a+F(1,4))==F(11,400)
    logs=Counter()
    failures=Counter()
    samples={}
    changed=0
    for P,b in parse():
        active=[j for j,x in enumerate(P) if x>=0]
        if len(active)<4:continue
        for l,t in combinations(range(6),2):
            pair=(1<<l)+(1<<t)
            if not wins(P,pair):continue
            if active[0]==0 and t==1 and P[1]<0:
                assert active[1]>=2 and l==0
                # The paper proves this alternative pair feasible, including all its truncations.
                t=active[1]
                pair=1+(1<<t)
                assert wins(P,pair)
                assert all(P[i]&(1<<t) for i in active if i>t)
                if t==2:assert all(P[i]&1 for i in active if i>=4)
                changed+=1
            ix=(0 if active[0] else 1 if t==1 else (4 if P[2]<0 else 2 if b else 3)
                if t==2 else 6 if P[t]<0 else 5)
            c=tuple(cost(P,b,pair,k) for k in (2,3,0))
            logs[ix,c]+=1
            if any(u>v for u,v in zip(c,LIMIT[ix])):
                failures[ix,c]+=1
                samples.setdefault((ix,c),(P,b,pair))
    table=[]
    for ix,limits in enumerate(LIMIT):
        data={q:n for (j,q),n in logs.items() if j==ix}
        assert data
        table.append(dict(group=ix+1,targets=limits,worst=list(map(max,zip(*data))),
                  total=sum(data.values()),peak=max(2*x+3*y+2*z for x,y,z in data)))
    return dict(moved=changed,rows=table,exceptions=[
        dict(row=g+1,counts=q,n=n,witness=samples[g,q]) for (g,q),n in failures.items()])

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--create',action='store_true')
    parser.add_argument('--probe',action='store_true')
    args=parser.parse_args()
    assert __debug__ and not(args.create and args.probe)
    res=prove()
    print(res,flush=True)
    if not args.probe:
        assert not res['exceptions']
        f=OUT/'cases.json'
        out=(json.dumps(res,ensure_ascii=False,indent=2)+'\n').encode()
        if args.create:
            with f.open('xb') as h:h.write(out)
        assert f.read_bytes()==out
        print('PASS A37 rows',len(res['rows']),'peak 7E N <= 24')
