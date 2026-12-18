"""Finite scalar action histories and relaxed target-strength descriptions for A36."""
from itertools import permutations
from math import comb
from collections import defaultdict
from functools import lru_cache
import numpy as np
from . import law

B=(1,2,4,8,16,32)
IDS=tuple(tuple(i for i,b in enumerate(B) if k&b) for k in range(64))
SIZE=tuple(x.bit_count() for x in range(64))
SUB=tuple(tuple(h for h in range(64) if h&k==h) for k in range(64))
FAIL=tuple(sum(1<<w for w in range(64) if w&k==k) for k in range(64))
BAD=tuple(tuple(FAIL[g]&~FAIL[b] for g in range(64))+(0,) for b in B)
def bitset(column):
    return int.from_bytes(np.packbits(column,bitorder='little').tobytes(),'little')

def few(x):return [i+1 for i in IDS[x]]

def types(n):
    # Counts of earlier values strictly more than tau below the current one,
    # including the zero baseline. Equalities with the threshold are weak.
    def rec(counts):
        j=len(counts)+1
        if j>n:
            yield counts
        else:
            for t in range(counts[-1] if counts else 0,j+1):
                yield from rec(counts+[t])
    orders=np.array(list(permutations(range(1,n+1))),dtype=np.int16)
    cuts=np.array(list(rec([])),dtype=np.int16)
    assert len(cuts)==comb(2*n+2,n+1)//(n+2)
    positions=orders[:,None,:]
    c=cuts[:,orders-1].transpose(1,0,2)
    u=np.zeros(c.shape,dtype=np.uint8)
    for j in range(n):
        # A nonactive item cannot trigger a violation, so its code is 64.
        u|=(positions[:,:,j,None]>=c).astype(np.uint8)<<j
    u[c==0]=64
    z=np.zeros((len(orders),len(cuts)),dtype=np.uint64)
    for j in range(n):z=(z<<7)|u[:,:,j]
    key=np.unique(z.ravel())
    return key

def event_tables():
    # Project six-column order types onto each prefix, then map each
    # (order type, mask) to an exact 64-bit event identifier.
    previous=np.zeros(1,dtype=np.uint64)
    book={0:0}
    graph=[]
    invalid=np.array(BAD,dtype=np.uint64)
    for n in range(1,7):
        keys=types(n)
        raw=np.array([(keys>>(7*(n-1-i)))&127 for i in range(n)],dtype=np.uint8).T
        x=np.zeros_like(keys)
        for i in range(n-1):
            v=raw[:,i]
            x=(x<<7)|np.where(v==64,64,v&((1<<(n-1))-1)).astype(np.uint64)
        links=np.searchsorted(previous,x)
        assert np.array_equal(previous[links],x)
        ids=np.empty((len(keys),1<<n),dtype=np.uint16)
        for mask in range(1<<n):
            e=np.zeros(len(keys),dtype=np.uint64)
            for j in IDS[((1<<n)-1)^mask]:
                col=raw[:,j]
                e|=invalid[j,np.where(col==64,64,col&mask)]
            vals,idx=np.unique(e,return_inverse=True)
            letters=[book.setdefault(int(v),len(book)) for v in vals]
            assert len(book)<65536
            ids[:,mask]=np.asarray(letters,dtype=np.uint16)[idx]
        graph.append((links,ids))
        previous=keys
    assert [len(k[0]) for k in graph]==[2,8,56,572,7712,129548]
    return graph,tuple(book),raw

class Scalar:
    def __init__(self):
        self.graph,self.events,raw=event_tables()
        self.n=len(raw)
        self.all=(1<<self.n)-1
        self.strict={}
        self.dominates={}
        self.late={}
        self.higher={}
        self.cache={}
        # strict[i,j] means advance i exceeds advance j by more than tau.
        for i in range(6):
            self.strict[i,6]=bitset(raw[:,i]!=64)
            for j in range(6):
                self.strict[i,j]=bitset((raw[:,i]!=64)&(raw[:,i]&B[j]==0))
        for i in range(6):
            for j in range(6):
                # Necessary conditions for the advance at j to be at least that at i.
                bad=0
                for l in range(7):bad|=self.strict[i,l]&~self.strict[j,l]
                for l in range(6):bad|=self.strict[l,j]&~self.strict[l,i]
                self.dominates[i,j]=self.all^bad
        for j in range(6):
            future=self.all
            for k in range(j+1,6):future&=self.dominates[k,j]
            for i in range(j):
                # Target j is stronger, but its time may be limited by its own arrival.
                self.higher[i,j]=self.dominates[i,j]|future
                late=future
                for k in range(j+1,6):late&=self.strict[i,k]
                self.late[i,j]=(self.all^self.strict[i,j])|late
    def table(self,point,left):
        key=(point.name,left)
        if key not in self.cache:
            safe=np.array([law.fits(e,point,left) for e in self.events],dtype=bool)
            row=np.arange(self.n)
            tabs={}
            for n in range(6,0,-1):
                links,index=self.graph[n-1]
                result=safe[index[row]]
                tabs[n]=tuple(bitset(v) for v in result.T)
                row=links[row]
            all_cuts=[]
            for t in range(64):
                pool=self.all
                for i in range(1,7):pool&=tabs[i][t&((1<<i)-1)]
                all_cuts.append(pool)
            if len(self.cache)>4:self.cache.clear()
            self.cache[key]=(tabs,all_cuts)
        return self.cache[key]
    def interval(self,lo,hi):
        self.lower,_=self.table(lo,False)
        self.upper,self.good=self.table(hi,True)
        for d in self.lower:
            for x,y in zip(self.lower[d],self.upper[d],strict=True):assert not x&~y
    def allowed(self,active,g,t,buy,compare):
        # All states must accept the proposed benchmark t. Every strict relation
        # also needs a permitted witness. A zero pool eliminates a description.
        pool=self.good[t]
        if compare:pool&=self.dominates[2,1] if buy&64 else self.higher[1,2]
        columns=[sum(B[i] for i in IDS[active] if g[i]&b) for b in B]
        for i in range(6):
            if not active&B[i]:pool&=~self.strict[i,6]
            for j in range(i):
                if g[i]&B[j]:pool&=~self.strict[i,j]
                if columns[j]&~columns[i]:pool&=self.dominates[i,j]
                if columns[i]&~columns[j] or (active&B[i] and not active&B[j]):
                    pool&=self.higher[j,i]
                if g[j]&B[i]:pool&=self.late[j,i]
        if not pool:return 0,[]
        needs=[]
        for j in range(7):
            # All strict tests against one comparator share a witness.
            witness=pool
            for i in IDS[active]:
                if j==6 or not g[i]&B[j]:
                    witness&=self.strict[i,j]
                    if j!=6:
                        for k in range(6):
                            if columns[j]&~columns[k]:witness&=self.strict[i,k]
            if not witness:return 0,[]
            needs.append(witness)
        for i in IDS[active]:
            # Compare i to its strongest failing target, padding with P.
            witness=pool&self.strict[i,6]
            for j in range(6):
                if not g[i]&B[j]:witness&=self.strict[i,j]
            if not witness:return 0,[]
            needs.append(witness)
        return pool,needs

def descriptions():
    # Project monotone strength cuts to prior protectors and three purchase bits.
    # All omitted information is recovered before any scalar refinement.
    count=0
    book=defaultdict(set)
    for ranks in permutations(range(1,7)):
        masks=[sum(b for b,v in zip(B,ranks) if v>=k) for k in range(7)]
        def visit(j,c):
            nonlocal count
            if j<6:
                cap=min([ranks[j]]+[c[h] for h in range(j) if ranks[h]>ranks[j]])
                for h in range(cap+1):visit(j+1,c+[h])
                return
            count+=1
            active=sum(b for b,t in zip(B,c) if t)
            if SIZE[active]<3:return
            full=tuple(masks[h] if h else 0 for h in c)
            prior=tuple(full[i]&(B[i]-1) for i in range(6))
            buy=2+4*(ranks[2]>=c[1])+8*(ranks[3]>=max(c[1:3]))+64*(ranks[1]>ranks[2])
            book[active,prior,buy].add(full)
        visit(0,[])
    assert count==1087545
    return {k:tuple(sorted(v)) for k,v in sorted(book.items())}

if __name__=='__main__':
    Q=Scalar()
    print('Order types',Q.n,len(Q.events))
    for x,y in zip(law.ROOTS,law.ROOTS[1:]):Q.interval(x,y)
    book=descriptions()
    print('Ranks and cuts',len(book),sum(map(len,book.values())))
