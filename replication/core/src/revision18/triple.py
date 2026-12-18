"""The only unresolved triple-benchmark configuration when the first three items are active."""
from functools import lru_cache
from collections import Counter
from .domain import Scalar,descriptions,B,BAD,FAIL,IDS,SUB
from . import law

def triple(scalar,book,lo,hi,verbose=False):
    scalar.interval(lo,hi)
    # Temporal masks 3 and 5 denote slots {1,2} and {1,3}.
    paths=((4,3),(4,5),(5,11),(5,13),(6,27),(6,29))
    guard=scalar.good[7]&scalar.upper[3][3]&scalar.upper[3][5]
    force=tuple(tuple(not law.fits(FAIL[h]&~FAIL[v],hi,True) for v in range(64)) for h in range(64))
    @lru_cache(None)
    def allows(e):return law.fits(e,lo)
    cnt=Counter()
    sample=[]
    for (active,prior,buy),matrices in book.items():
        if active!=63 or not prior[1] or not prior[2]:continue
        cnt['records']+=1
        if any(force[prior[j]&7][B[j]] for j in range(3,6)):continue
        if force[prior[2]][4]:continue
        def union(n,s):
            e=0
            for k in IDS[((1<<n)-1)^s]:e|=BAD[k][prior[k]&s]
            return e
        if any(allows(union(n,s)) for n,s in paths):continue
        cnt['expand']+=1
        for g in matrices:
            def legal(cut,s):
                for h in SUB[s]:
                    uncovered=sum(B[k] for k in IDS[cut^s] if not g[k]&(s^h))
                    if force[h][uncovered]:return False
                return True
            if not all(legal((1<<d)-1,7) for d in (4,5,6)):continue
            if not legal(7,3) or not legal(7,5):continue
            cnt['scalar']+=1
            pool,needs=scalar.allowed(active,g,7,buy,True)
            pool&=guard
            if not pool or any(not pool&z for z in needs):continue
            if any(not pool&~scalar.lower[n][s] for n,s in paths):continue
            cnt['open']+=1
            if len(sample)<2:sample.append((g,buy))
    if verbose:print('Triple',lo.name,hi.name,dict(cnt),sample,flush=True)
    return dict(mode='triple',lo=lo.name,hi=hi.name,stages=dict(cnt),open=cnt['open'])

if __name__=='__main__':
    from argparse import ArgumentParser
    p=ArgumentParser()
    p.add_argument('limits',nargs='+')
    args=p.parse_args()
    q=Scalar()
    book=descriptions()
    for arg in args.limits:
        a,b=arg.split(',')
        triple(q,book,law.root(a),law.root(b),True)
