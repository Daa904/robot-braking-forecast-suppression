"""A60. Information in the last request bit. No third-party packages.
Run anywhere with --standalone, or --pairs path/to/webots34/pairs.csv.
"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from itertools import product
from functools import lru_cache
from argparse import ArgumentParser
import json,csv,io
HERE=Path(__file__).resolve().parent
SPEC='71865265988b8528f20f896355c743d4c41f067659268eabbacf944fefaa13e3'
C=8
D,V,B,U,Y=map(Q,['1.2','.20','.24','.06','7'])
TAU=Q(1,50)
CAP=Q(3,100)
def prob(w,p=Q(1,20),a=Q(7,10)):
    last=None
    z=Q(1)
    for i in range(6):
        drop=bool(w&1<<i)
        q=p if last is None else a if last else p*(1-a)/(1-p)
        z*=q if drop else 1-q
        last=drop
    return z
LAW=[prob(w) for w in range(64)]
LOSS=LAW[31]
FEE=prob(31,a=Q(4,5))
assert sum(LAW)==1 and LOSS==Q('0.0036015') and FEE==Q('.004096')
assert 7*FEE==Q('.028672')<CAP<8*FEE
def info(i,j,k):
    if k==i==j:return 7098,190,210
    if k==i:return 7048,199,215
    if k==j:return 7045,187,201
    return 7045,190,210
def planning(y,v):
    coasting=(D-U*y-((v-U)**2+U**2)/(2*B))/(v-U)
    baseline=D/v-v/(2*B)
    assert 0<coasting<baseline
    return coasting

@lru_cache(maxsize=None)
def dynamics(last,v_min,v_max,k):
    lo,hi=Q(v_min,1000),Q(v_max,1000)
    targets=[Q('7.140')]*5+[Q(last,1000)]
    assert lo<=V<=hi and hi**2<2*B*D and D/lo+(lo/2-U)/B<Y
    # The numerator is positive after splitting off -(v-U)/(2B). The slow
    # and fast speed endpoints thus bound every admissible planning time.
    assert D-U*max(targets)-U**2/(2*B)>0
    mid=(lo+hi)/2
    signals=[]
    for r,y in enumerate(targets):
        time=Q(60+30*r+2*k,50)
        assert y>Y and all(previous>=y for previous in targets[:r])
        assert time+Q('.045')<planning(y,hi)
        assert planning(Y,lo)-planning(y,lo)>TAU
        quiet=min(planning(Y,mid),y-Q('1.14'))<=max(time+Q('.045'),planning(y,mid))+TAU
        signals.append(64+32+((1<<r)-1)+128*int(r==5 and quiet))
    assert signals[:5]==[96,97,99,103,111] and (signals[5]&127)==127
    ref=[planning(y,V) for y in targets]
    c=planning(Y,V)
    assert c==Q(439,84)
    assert planning(Y,lo)<Q(32,5)
    outcomes={}
    for keep in (False,True):
        times=[]
        for w in range(64):
            received=[h for r,h in enumerate(ref) if not w&1<<r and (r<5 or keep)]
            times.append(min([c]+received))
        outcomes[keep]=tuple(times)
    return tuple(signals),outcomes

def verify_events(path):
    trace={}
    if path:
        with path.open(encoding='utf8',newline='') as f:
            for row in csv.DictReader(f):
                r=row['policy']
                key=(r,int(row['link']),int(row['mask']))
                assert key not in trace
                assert Q(int(row['permission_tick'])-160,50)>Q(32,5)
                trace[key]=Q(row['brake_s'])
        assert len(trace)==6*8*64
    checked=seen=0
    unique={}
    for i,j in product(range(C),repeat=2):
        tests=[dynamics(*info(i,j,k),k) for k in range(C)]
        assert [s[0][-1] for s in tests]==[127 if k==j else 255 for k in range(C)]
        partial=tuple(tuple(w&127 for w in out[0]) for out in tests)
        unique[partial]=True
        gap=[[out[1][False][w]-out[1][True][w] for w in range(64)] for out in tests]
        assert all(min(row)>=0 for row in gap)
        for k in range(C):
            assert [w for w,v in enumerate(gap[k]) if v>TAU]==([31] if i==k else [])
            assert 1000*gap[k][31]==(42 if k==i==j else Q(144,7) if i==k else Q(135,7))
        for chosen in range(C):
            events=[w for w in range(64) if any(k!=chosen and gap[k][w]>TAU for k in range(C))]
            assert events==([] if i==chosen else [31])
            assert sum(LAW[w] for w in events)==(0 if i==chosen else LOSS)
            checked+=64
        if trace and (i,j) in ((0,0),(7,0)):
            for k,w,m in product(range(C),range(64),'ABT'):
                key=('G' if i==0 else 'R')+m
                keep=m=='A' or k==(j if m=='T' else 7)
                assert trace[key,k,w]==tests[k][1][keep][w]
                seen+=1
    assert checked==32768 and len(unique)==1 and seen==len(trace)
    return dict(placements=64,transcripts=1,action_word_checks=checked,webots_rows=seen,
                active_high_ms=42,active_low_ms='144/7',quiet_ms='135/7',
                no_bit_randomized=str(LOSS*Q(7,8)),no_bit_deterministic=str(LOSS),
                all_omit_worst=str(8*FEE),fixed_bill=str(7*FEE))
def game():
    # Lower certificate uses uniform I and a symmetric off-diagonal signal law.
    rows=[]
    for k in range(41):
        eta=Q(k,40)
        a=min(eta,Q(7,8))
        risk=LOSS*a
        joint=[[((1-a) if i==j else a/7)/8 for j in range(8)] for i in range(8)]
        assert all(sum(v)==Q(1,8) for v in joint)
        assert all(sum(v)==Q(1,8) for v in zip(*joint))
        best=sum(max(v) for v in zip(*joint))
        assert best==1-a and (1-best)*LOSS==risk
        # Two feasible response kernels. Each pure choice satisfies the bill.
        assert risk==min(eta*LOSS,Q(7,8)*LOSS)
        rows.append(dict(error_upper=str(eta),best_loss=str(risk),
                         error_pct=float(100*eta),risk_pct=float(100*risk),
                         improvement_pp=float(100*(Q(7,8)*LOSS-risk))))
    return rows

def main(opt):
    root=HERE.parents[1]/'实验结果'/'时机信息60'
    if opt.standalone or opt.pairs:
        selected=Path(opt.pairs) if opt.pairs else None
    else:
        assert sha256((root/'方案.md').read_bytes()).hexdigest()==SPEC
        selected=root.parent/'Webots34'/'full_20261218_111037_595384'/'analysis'/'pairs.csv'
    checks=verify_events(selected)
    rows=game()
    if not (opt.standalone or opt.pairs):
        data=dict(protocol=SPEC,program=sha256(Path(__file__).read_bytes()).hexdigest(),
                  pairs=sha256(selected.read_bytes()).hexdigest(),checks=checks)
        s=io.StringIO()
        out=csv.DictWriter(s,fieldnames=rows[0],lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
        for n,v in [('certificate.json',json.dumps(data,indent=2)+'\n'),('value.csv',s.getvalue())]:
            p=root/n
            if opt.create:
                with p.open('xb') as fp:fp.write(v.encode())
            assert p.read_bytes()==v.encode()
    print('PASS 8 by 8 signal construction',checks)
    print('PASS 41 symmetric lower distributions, breakpoint at 7/8')
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--standalone',action='store_true')
    p.add_argument('--create',action='store_true')
    p.add_argument('--pairs')
    if not __debug__:raise ValueError('Run without -O')
    main(p.parse_args())
