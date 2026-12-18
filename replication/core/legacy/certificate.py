"""A29. A portable finite certificate, standard library only.

Enumerate the 6-slot events occurring for one fixed hidden state. Prove a
threshold result for a continuum of erasure rates, persistences and budgets.
No simulator data, floating point arithmetic, or symbolic package is needed.
"""
from itertools import product
from math import comb
from collections import Counter
from argparse import ArgumentParser
from hashlib import sha256
import json

def events():
    # Free enumeration by role assignments. A retained position may be
    # irrelevant to all guard sets; it still has a potential erasure.
    seen=set()
    for role in product(range(3),repeat=6):
        sent=[i for i,t in enumerate(role) if t==1]
        omit=[i for i,t in enumerate(role) if t==2]
        if not sent or not omit: continue
        sets=[sum(1<<i for i,b in zip(sent,g) if b) for g in product(range(2),repeat=len(sent)) if any(g)]
        for masks in product(sets,repeat=len(omit)):
            ordered=sorted(set(masks),key=int.bit_count)
            if ordered[0].bit_count()!=1 or any(x&~y for x,y in zip(ordered,ordered[1:])): continue
            event=sum(1<<word for word in range(64)
                      if any((word>>i)&1==0 and word&mask==mask for i,mask in zip(omit,masks)))
            seen.add(event)
    return sorted(seen)

def tensor(q,degree):
    # Put 5 real and (degree - 5) dummy refresh opportunities in a line.
    # Uniformly choosing k refreshes gives Bernstein coefficient k.
    # For a block coloring with l lost and m received blocks, divide out
    # p(1-p), and write p^(l-1)(1-p)^(m-1) in degree 4 on [0,1/q].
    # Use unnormalized Bernstein coefficients: the quotient p is t/q.
    assert degree>=5 and q>=2
    terms=[[[0]*5 for _ in range(degree+1)] for _ in range(64)]
    for cut in range(32):
        r=cut.bit_count()
        for word in range(1,63):
            if (word^(word>>1))&31&~cut: continue
            l=(word&(1|cut<<1)).bit_count()
            m=r+1-l
            assert l>=1 and m>=1 and r>=1
            # q^4 p^(l-1)(1-p)^(m-1) = q^(5-r) t^(l-1) (q-t)^(m-1).
            for a in range(m):
                for b in range(6-r):
                    j=l-1+a+b
                    num=comb(m-1,a)*(q-1)**a*q**(m-1-a)*comb(5-r,b)*q**(5-r)
                    for u in range(degree-4):
                        terms[word][r+u][j]+=num*comb(degree-5,u)
    return terms

def test(degree=7,q=7):
    terms=tensor(q,degree)
    checks=0
    parts=Counter()
    examples=[]
    records=events()
    assert len(records)==3246
    for e in records:
        words=[w for w in range(64) if e>>w&1]
        assert 0 not in words and 63 not in words
        prev=[0]*5
        for i in range(1,degree+1):
            row=[sum(terms[w][i][j] for w in words) for j in range(5)]
            nondecreasing=all(row[j]*comb(degree,i-1)>=prev[j]*comb(degree,i) for j in range(5))
            above=all(row[j]>=q**4*comb(4,j)*comb(degree,i) for j in range(5))
            if not nondecreasing and not above:
                if len(examples)<3: examples.append(dict(event=f'{e:016x}',step=i,prev=prev,row=row))
                parts['unresolved']+=1
            elif nondecreasing:
                parts['nondecreasing']+=1
            else:
                parts['already_above']+=1
            prev=row
            checks+=1
    return dict(events=len(records),degree=degree,maximum_p='1/'+str(q),steps=checks,
                signs=dict(parts),first_unresolved=examples,
                events_sha=sha256(''.join(f'{e:016x}\n' for e in records).encode()).hexdigest())

if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--degree',type=int,default=7)
    p.add_argument('--q',type=int,default=7)
    args=p.parse_args()
    print(json.dumps(test(args.degree,args.q),indent=2))
