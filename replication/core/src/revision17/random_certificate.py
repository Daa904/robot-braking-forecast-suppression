"""A34 exact comparison certificate. Python standard library only, with no solver or project imports."""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from itertools import permutations,product,combinations
from math import lcm,prod
from hashlib import sha256
import json

P,A,DELTA=F(1,20),F(7,10),F(3,100)
POSITIONS=range(6)
BITS=tuple(1<<i for i in POSITIONS)
PAIRS=tuple(x|y for x,y in combinations(BITS,2))
POPCOUNT=tuple(i.bit_count() for i in range(64))


def stationary(p,a):
    q=p*(1-a)/(1-p)
    trans=((1-q,q),(1-a,a))
    mass=[]
    for w in range(64):
        seq=[int(bool(w&b)) for b in BITS]
        mass.append((1-p,p)[seq[0]]*prod(trans[k][l] for k,l in zip(seq,seq[1:])))
    den=lcm(*(v.denominator for v in mass))
    assert sum(mass)==1
    return tuple(int(v*den) for v in mass),den


MASS,UNIT=stationary(P,A)
# Probability times (1-p)^5, in the tensor basis before normalization.
def expand(word):
    # Every factor is affine in each of p and a. Use integer corner interpolation.
    d={(0,0):1}
    for h,b in enumerate(BITS):
        old=h>0 and bool(word&(b>>1))
        lost=bool(word&b)
        temp=Counter()
        for r,p in enumerate((2,5)):
            for s,a in enumerate((70,95) if h else (0,)):
                if not h:
                    weight=p if lost else 100-p
                elif old:
                    weight=(100-p)*(a if lost else 100-a)
                else:
                    loss=p*(100-a)
                    weight=loss if lost else (100-p)*100-loss
                for (i,j),n in d.items():temp[i+r,j+s]+=n*weight
        d=temp
    return [d[i,j] for i in range(7) for j in range(6)]


COEFF=list(zip(*(expand(w) for w in range(64))))
RISK=tuple(tuple(sum(1<<w for w in range(64) if w&b==0 and w&m==m) for m in range(64)) for b in BITS)


@lru_cache(None)
def safe(event):
    bad=[w for w in range(64) if event>>w&1]
    if 100*sum(MASS[w] for w in bad)>3*UNIT:return False
    # Sufficient all-law check, including the equality boundary.
    assert all(100*sum(c[w] for w in bad)<=3*sum(c) for c in COEFF)
    return True


def signatures():
    """Ranks 1..6 for clipped targets. A later smaller target cannot require a higher cut."""
    unique=set()
    total=0
    for rank in permutations(range(1,7)):
        above=[sum(b for b,v in zip(BITS,rank) if v>=h) for h in range(7)]
        def rec(i,cut):
            nonlocal total
            if i==6:
                total+=1
                c=tuple(-1 if t==0 else above[t]&(b-1) for t,b in zip(cut,BITS))
                buy3=rank[2]>=cut[1]
                unique.add((c,buy3))
                return
            hi=min([rank[i]]+[cut[j] for j in range(i) if rank[j]>rank[i]])
            for z in range(hi+1):rec(i+1,cut+[z])
        rec(0,[])
    return total,sorted(unique)


def can_omit(i,guard):
    # Zero protectors, or only one at a gap of at least three, are impossible.
    return guard and (guard.bit_count()>1 or BITS[i]<=4*guard)


def bound(sig,tab,menu):
    prior,buy3=sig
    active=[i for i,p in enumerate(prior) if p>=0]
    if len(active)<=3:return
    possible=[t for t in PAIRS if all(t&BITS[i] or can_omit(i,prior[i]&t) for i in active)]
    if not possible:return
    # The lists are sets of previously sent slots. When neither implication is
    # decisive, the overestimate keeps BOTH decisions, independently in each arm.
    for t in possible:
        final=[]
        for arm in (2,3,0):
            choices=[0]
            for i in active:
                b=BITS[i]
                next_choices=[]
                for s in choices:
                    take=arm==i+1 and s.bit_count()==1 and (arm==2 or buy3)
                    if take:
                        next_choices.append(s+b)
                        continue
                    if not can_omit(i,prior[i]&s):
                        assert t&(b*2-1)&~s
                        next_choices.append(s+b)
                        continue
                    next_choices.append(s)
                    if t&(b*2-1)&~s==0:continue
                    event=0
                    for j in active:
                        if j>i:break
                        if not s&BITS[j]:event|=RISK[j][prior[j]&s]
                    if not safe(event):next_choices.append(s+b)
                choices=next_choices
            final.append(max(POPCOUNT[m] for m in choices))
        x,y,z=final
        tab[t,tuple(final)]+=1
        menu[prior[:3]+(int(buy3),)].add(tuple(final))
        assert 2*x+3*y+2*z<=24,(sig,t,final)


def lower():
    """Down and up paths share the numerical two-item prefix, before any coin is seen."""
    inputs=([330,150,30,60,90,120],[330,150,300,180,210,240])
    assert inputs[0][:2]==inputs[1][:2]
    out=[]
    for path,opt in zip(inputs,[3,5]):
        history=[0]
        minima=[]
        for i,b in enumerate(BITS):
            def accepted(s):
                bad=0
                for w in range(64):
                    full=max([0]+[path[j] for j in range(i+1) if not w&BITS[j]])
                    sub=max([0]+[path[j] for j in range(i+1) if s&BITS[j] and not w&BITS[j]])
                    if full>sub+20:bad|=1<<w
                return safe(bad)
            history=[u for s in history for u in (s,s+b) if accepted(u)]
            minima.append(min(h.bit_count() for h in history))
        assert opt in history and minima==[1,1,1,2,2,2]
        for s in history:
            x,y=int(bool(s&2)),int(bool(s&4))
            assert s&1 and s.bit_count()>=(4-2*x+y if opt==3 else 4+x-2*y)
        out.append(dict(advances_ms=path,feasible_paths=len(history),minima=minima))
    # If 1+s is achievable, downward implies x+s>=1. On upward, 4*s>=2+3*x.
    # Thus 7*s>=5. The three arms reach 12/7.
    return out


def prove():
    if not __debug__:raise ValueError('Assertions required')
    risk3=F(sum(m for w,m in enumerate(MASS) if w&1 and not w&8),UNIT)
    assert risk3>DELTA and A>=P
    paths=lower()
    raw,types=signatures()
    counts=Counter()
    menu={prior[:3]+(int(flag),):set() for prior,flag in types}
    for sig in types:bound(sig,counts,menu)
    def trim(key,vectors):
        allowed=[b for b in range(4) if all(2*x+b*y+(5-b)*z<=24 for x,y,z in vectors)]
        assert 3 in allowed
        return dict(key=key,third=min(allowed),choices=allowed,cases=len(vectors))
    reduced=[trim(key,vs) for key,vs in sorted(menu.items())]
    def profile(t):
        opts=[x for k,x in counts if k==t]
        active=[x for x in opts if all(x==y or any(a>b for a,b in zip(x,y)) for y in opts)]
        return dict(slots=[i+1 for i,b in enumerate(BITS) if t&b],cases=sum(counts[t,x] for x in opts),
                    pareto=sorted(active),maximum=max([2*x+3*y+2*z for x,y,z in opts] or [0]))
    text=json.dumps(types,separators=(',',':'))
    return dict(upper='12/7',lower='12/7',gap3=str(risk3),raw=raw,signatures=len(types),
                signatures_hash=sha256(text.encode()).hexdigest(),obligations=sum(counts.values()),
                reduced=reduced,comparison=[profile(t) for t in PAIRS],paths=paths)


if __name__=='__main__':
    print(json.dumps(prove(),separators=(',',':')))

