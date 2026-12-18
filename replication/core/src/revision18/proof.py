"""Run the A36 comparison proof. With no arguments it verifies an existing certificate."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
import json
from . import law,lower,domain,triple,verify
from .verify import BANDS,reserve,SIZE,B,IDS

SPEC='56a55e912b81ed02345929250040edfe20c3826e6f70fccc4f72498efc413e88'
OUT=Path(__file__).resolve().parents[2]/'实验结果'/'随机分区36'
PART={'A':('.455',),'E':('g4',)}
def save(f,body,create):
    raw=(json.dumps(body,default=str,ensure_ascii=False,indent=2)+'\n').encode()
    if create and not f.exists():
        with f.open('xb') as h:h.write(raw)
    assert f.read_bytes()==raw,f
def digest(f):return sha256(f.read_bytes()).hexdigest()

def full_three(mode):
    """First three active, j=3. Slower branch buys the third packet only
    after comparing the two downward-closed sets for skipping packet 4.
    Branch order is {1,2}, {1,3}, {1,2,3} at the end of round 3."""
    num,base=BANDS[mode][2:]
    d=sum(base.values())
    x=base[9]
    assert x==num-d
    # Cases with item 2 compulsory. At most a fifth of seeds buys a noncompulsory third.
    assert F(11,5)<=2*F(num,d) and max(F(4*5+3,5),F(4*4+6,5))<=3*F(num,d)
    # With 2 optional, if 3 must be sent even after 2 then competitors
    # of size two include {1,3}, and any size-three path facing five
    # greedy sends must include all three.
    assert max(3*x+2*(d-x),2*d)<=2*num
    assert max(3*x+5*(d-x),5*x+4*(d-x))<=3*num
    result=[]
    for stronger12 in (True,False):
        y={'A':(1,4),'B':(0,2)}[mode][0 if stronger12 else 1]
        w=(x-y,d-x,y)
        assert min(w)>=0 and sum(w)==d
        # For M=2 the other two-send path has at most four sends if it
        # can also omit packet 4. All three initial sends include either.
        costs12=(2,5 if stronger12 else 4,3)
        costs13=(4 if stronger12 else 5,2,3)
        score=lambda counts:sum(u*v for u,v in zip(w,counts,strict=True))
        assert max(score(costs12),score(costs13))<=2*num
        # Both two-send branches at five implies T={1,2,3}, and is
        # impossible in B by the separate triple check.
        candidates=[(4,5,5),(5,4,5)]
        if mode=='A':candidates.append((5,5,3))
        assert max(map(score,candidates))<=3*num
        result.append(dict(inclusion='12 contains 13' if stronger12 else '13 contains 12',
                  copies=w,M2=[score(costs12),score(costs13)],M3=[score(k) for k in candidates]))
    return result

def short_cases(mode,book):
    num,rule=BANDS[mode][2:]
    mass=sum(rule.values())
    assert num>=mass
    # If the optimum is one, its first active representative remains
    # feasible. Any previously sent additions preserve it.
    worst=0
    voluntary=defaultdict(int)
    for (active,g,buy) in book:
        charge=0
        for tag,weight in rule.items():
            sent=B[IDS[active][0]]
            count=0
            for i in IDS[active][1:]:
                if reserve(tag,i,sent,active,g,buy):
                    count+=1
                    sent|=B[i]
            charge+=weight*count
            voluntary[tag]=max(voluntary[tag],count)
        worst=max(worst,charge)
    assert mass+worst<=num
    # Descriptions with one or two active items have at most one purchase.
    for active in range(1,64):
        if SIZE[active]>2:continue
        for buy in (2,6,10,14,66,70,74,78):
            charge=0
            for tag,w in rule.items():
                sent=B[IDS[active][0]]
                for i in IDS[active][1:]:
                    if reserve(tag,i,sent,active,(0,)*6,buy):charge+=w
            assert mass+charge<=num
    if mode in 'CD':
        assert max(voluntary.values())<=1 and 5*mass<=3*num
    if mode in 'EFGH':
        assert max(voluntary.values())<=2
        # H and arms restricted to the fourth purchase can use at most
        # four packets if M=3. The remaining arms can use at most five.
        assert sum(w*(4 if k in (0,4,14,24) else 5) for k,w in rule.items())<=3*num
    # Four-packet optimum: sending all six is impossible with zero or one
    # voluntary decision, as it would make five positions mandatory.
    assert sum(w*(5 if k in (0,2,3,4,9,14,24) else 6) for k,w in rule.items())<=4*num
    assert 6*mass<=5*num
    return dict(single=mass+worst,denominator=mass,observed_purchases=dict(voluntary))

def run():
    if not __debug__:raise ValueError('Run with Python assertions enabled')
    book=domain.descriptions()
    scalar=domain.Scalar()
    registry=dict(boundaries=[x.info() for x in law.ROOTS],scalar=scalar.n,events=len(scalar.events),
                   coarse=len(book),full=sum(map(len,book.values())),bands=[])
    for mode,(a,b,num,mix) in BANDS.items():
        lo,hi=map(law.root,(a,b))
        ratio=F(num,sum(mix.values()))
        info=lower.lower(mode,lo,hi)
        assert F(info['ratio'])==ratio
        row=dict(name=mode,lo=a,hi=b,ratio=str(ratio),weights=mix,
                 simple=short_cases(mode,book),witness=info,checks=[])
        endpoints=[lo,*map(law.root,PART.get(mode,())),hi]
        for x,y in zip(endpoints,endpoints[1:]):
            assert F(x.hi,x.den)<F(y.lo,y.den)
            item=verify.relax(scalar,book,mode,x,y)
            assert item['open']==0,item
            row['checks'].append(item)
        if mode in 'AB':row['three_active']=full_three(mode)
        if mode=='B':
            item=triple.triple(scalar,book,lo,hi)
            assert item['open']==0,item
            row['checks'].append(item)
        print('PASS',mode,a,b,ratio,'remaining',sum(z['open'] for z in row['checks']),flush=True)
        registry['bands'].append(row)
    return registry

if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--create',action='store_true')
    p.add_argument('--local',type=Path,default=OUT)
    args=p.parse_args()
    folder=args.local
    record=run()
    save(folder/'certificate.json',record,args.create)
    if folder==OUT:
        assert digest(OUT/'方案.md')==SPEC
        programs=[Path(x.__file__) for x in [law,lower,domain,verify,triple]]
        programs.append(Path(__file__))
        save(OUT/'hashes.json',{f.name:digest(f) for f in [*programs,OUT/'方案.md',OUT/'certificate.json']},args.create)
    print('PASS continuous band proof',digest(folder/'certificate.json'))
