"""Small exact examples from the paper, standard library only."""
from fractions import Fraction as F
from itertools import product
from math import lcm
from functools import lru_cache
from word_algebra import word_mass,columns

BITSETS=tuple(tuple(i for i in range(6) if x>>i&1) for x in range(64))
FAILED=tuple(sum(1<<w for w in range(64) if w&mask==mask) for mask in range(64))
BAD=tuple(tuple(FAILED[m]&~FAILED[1<<i] for m in range(64)) for i in range(6))


@lru_cache(None)
def law(p=F(1,20),a=F(7,10)):
    weights=[word_mass(w,p,a) for w in range(64)]
    den=lcm(*(x.denominator for x in weights))
    m=tuple(int(w*den) for w in weights)
    assert sum(m)==den
    return m,den


def risk(advance,mask,cap_ms,prob):
    """Early slots, known state, late clearance. Stop at the first irrevocable action."""
    w,d=prob
    full=(1<<len(advance))-1
    def moved(sent,word):
        return max([0]+[advance[i] for i in BITSETS[sent&~word]])
    bad=sum(w[p] for p in range(64) if moved(full,p)-moved(mask,p)>cap_ms)
    return F(bad,d)


def sharp():
    p=F(1,20)
    iid=law(p,p)
    triplet=[F(150,11),F(150,11),F(360,11)]
    individual=[risk(triplet,7^(1<<i),20,iid) for i in range(3)]
    assert individual==[0,0,F(2375,1000000)] and risk(triplet,0,20,iid)==1-p
    path=[180,150,150,30,60,90]
    feasible=[0]
    minima=[]
    for depth in range(1,7):
        feasible=[y for x in feasible for y in (x,x|(1<<(depth-1)))
                  if risk(path[:depth],y,20,law())<=F(3,100)]
        minima.append(min(x.bit_count() for x in feasible))
    assert minima==[1,1,1,2,2,2] and 3 in feasible
    assert min(x.bit_count() for x in feasible if x&7==1)==4
    assert all(any((x&((1<<h)-1)).bit_count()>m for h,m in enumerate(minima,1)) for x in feasible)
    print('PASS opening and six-slot lower example. Prefix minima',minima,'cannot be attained jointly.')
    # Critical slot is 4 here. Equality is an admissible charge.
    def onset(a):
        return next((j for j in range(2,7) if p*(1-a**(j-1))>F(3,100)),7)
    assert [onset(F(x,100)) for x in [39,40,70,75,81,85]]==[2,3,4,5,6,7]
    # Section III. No adjacent erasures, yet the first action differs by 3/55 s.
    d,v,b,u=F(8),F(7,5),F(1),F(3,10)
    def action(y):
        return min(d/v-v/(2*b),max(0,(d-u*y-((v-u)**2+u*u)/(2*b))/(v-u)))
    assert action(F('7.4'))-action(F('7.6'))==F(3,55)
    print('PASS isolated erasures 1 and 3 and the 3/55 s delay.')


def rectangle():
    """Enumerate all guard assignments, including non-nested ones. Paper IV-E."""
    m,d=law()
    vectors=columns()
    # Precomputed 8-word slices for exact integer additions.
    def discrete(f):
        return [[sum(f[8*b+i] for i in range(8) if z>>i&1) for z in range(256)] for b in range(8)]
    weights=discrete(m)
    tables=[(discrete(col),sum(col)) for col in vectors]
    events=set()
    configs=0
    for labels in product((0,1,2),repeat=6):
        omitted=[i for i,k in enumerate(labels) if k==2]
        sent=sum(1<<i for i,k in enumerate(labels) if k==1)
        possible=[x for x in range(64) if x&sent==x]
        for guards in product(possible,repeat=len(omitted)):
            event=0
            for i,s in zip(omitted,guards):
                event|=BAD[i][s]
            events.add(event)
            configs+=1
    assert configs==30011 and len(events)==18306
    fails=0
    for event in events:
        slices=event.to_bytes(8,'little')
        def total(parts):
            return sum(part[i] for part,i in zip(parts,slices))
        if 100*total(weights)>3*d:
            fails+=1
        else:
            assert all(100*total(parts)<=3*den for parts,den in tables)
    assert fails==13230
    print('PASS',configs,'assignments,',len(events),'unions,',fails,'rejected,',len(events)-fails,'certified.')


if __name__=='__main__':
    sharp()
    rectangle()
