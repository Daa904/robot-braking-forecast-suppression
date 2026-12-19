"""Fixed-input policy comparison, integrated delay tails and forced fallbacks."""
from common import *
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
import argparse
D=cert.DEN
weight=np.array(cert.MASS,dtype=np.int64)
SHARES=7
TOTAL=D*SHARES
def delta(vis,ms,timeout):
    box,p,y,f=vis
    m=sim.first(*[(l+h)/2 for l,h in zip(box[::2],box[1::2])],y)
    last=np.zeros_like(p)
    tick=np.full(p.shape,-10)
    s=np.zeros(len(p),np.uint8)
    for j in range(6):
        take=(y[j]>p)&((np.abs(m[j]-last)>ms/1000)|((j-tick)*400>timeout))
        last[take]=m[j,take]
        tick[take]=j
        s[take]|=1<<j
    return s

def train(out):
    target=0
    grid=np.zeros((5,301),dtype=np.int64)
    for i in range(8):
        vis,_=sim.generate(22700000819+200003*i)
        ent=old.entries(vis)
        _,_,H,X,Y,h,*_=rep.schedules(vis,ent,True)[0].T
        assert H.shape==(N,)
        h=h.astype(np.int64)
        target+=int((2*old.POP[X]+h*old.POP[Y]+(5-h)*old.POP[H]).sum())
        box,p,y,f=vis
        m=sim.first(*[(l+u)/2 for l,u in zip(box[::2],box[1::2])],y)
        for k in range(5):
            # Evaluate the threshold grid in blocks.
            for left in range(0,301,32):
                threshold=np.arange(left,min(left+32,301))[:,None]/1000
                last=np.zeros((len(threshold),N))
                tick=np.full(last.shape,-10,np.int8)
                for j in range(6):
                    take=(y[j]>p)&((np.abs(m[j]-last)>threshold)|((j-tick)>k+1))
                    last=np.where(take,m[j],last)
                    tick[take]=j
                    grid[k,left:left+len(threshold)]+=take.sum(axis=1)
    k,t=np.unravel_index(np.abs(grid*7-target).argmin(),grid.shape)
    chosen=dict(ms=int(t),timeout=400*(int(k)+1),L_count7=target,baseline=int(grid[k,t]),n=N*8)
    save(out/'calibration.json',dict(chosen=chosen,grid=grid.tolist()))
    print('Frozen',chosen,flush=True)

def witness(vis,hidden,i,word,col,mask,ref,actual):
    box,p,y,f=vis
    (d,v,b),arr,rc=hidden
    return dict(batch=i,index=int(col),word=int(word),mask=int(mask),d=float(d[col]),v=float(v[col]),b=float(b[col]),
        P=float(p[col]),targets=y[:,col].tolist(),times=arr[:,col].tolist(),clear=float(rc[col]),
        t_A=float(ref[word,col]),t_H=float(actual[word,col]),delay_ms=float((actual-ref)[word,col]*1000))

def perf(mask,lo,risk,cost,worst,active):
    pos=lo>0
    return dict(cost7=int(cost.sum()),risk7=int(risk.sum()),peak7=int(risk.max()),over=int((risk>3*TOTAL//100).sum()),
        branch_peak=int(worst.max()),branch_over=int((worst>cert.LIMIT).sum()),
        hits=int((pos&(cost==7*lo)).sum()),max_ratio=float((cost[pos]/(7*lo[pos])).max()),
        at_zero=int(cost[~pos].sum()),active_risk7=int(risk[active].sum()))

def batch(job):
    out,i=job
    pars=load(out/'calibration.json')['chosen']
    vis,hidden=sim.generate(seed(i))
    ent=old.entries(vis)
    tab,on=rep.schedules(vis,ent,True)
    pre,post,H,X,Y,h,*mins=tab.T
    assert H.shape==(N,)
    G,_,_,_,E=old.select(vis,ent)[0]
    assert np.array_equal(E,H)
    old_data=json.loads((rep.DATA/'39-checks.json').read_bytes())[str(seed(i))]
    assert digest(np.vstack((pre,post,E,H,X,Y,h,*mins)))==old_data['digest']
    check=next(t for t in rep.read('39-paired.csv') if int(t['seed'])==seed(i))
    assert on['queries']==int(check['positions']) and on['joint']==int(check['joint'])
    h=h.astype(np.int64)
    lo=mins[-1].astype(np.int64)
    A=np.array([t[0] for t in ent],np.uint8)
    active=np.array([t[1]!=0 for t in ent])
    assert (active==(lo>0)).all()
    z,cap=rep.points(vis,hidden)
    ref=old.activation(z,cap,A)
    clear=hidden[2]
    plan=dict(A=A,D14=delta(vis,14,400),Dfit=delta(vis,pars['ms'],pars['timeout']),G2=G,early=pre,timely=post,H=H,H2=X,H3=Y)
    draws=np.random.default_rng([seed(i),77091]).integers(0,7,N)
    signed=load(out/'runtime.json')['batches'][i] if (out/'runtime.json').exists() else None
    for r in 'HRL':
        m=H if r=='H' else np.where(draws<2,X,np.where(draws<2+(3 if r=='R' else h),Y,H))
        if signed:assert digest(m)==signed[r]['sha'],(i,r)
        for j in range(6):
            cut=(1<<j)-1
            recovery=(m&cut)|(A&(63^cut))
            assert ((recovery&m)==m).all() and ((recovery|A)==A).all()
            assert ((recovery&cut)==(m&cut)).all()
    table={}
    branches={}
    mismatch=[]
    components={}
    examples={}
    for key,mask in plan.items():
        actual=old.activation(z,cap,mask)
        diff=actual-ref
        assert (diff>=0).all()
        violation=rep.event(diff)
        risk=weight@violation.astype(np.int64)
        sent=old.POP[mask].astype(np.int64)
        table[key]=perf(mask,lo,7*risk,7*sent,risk,active)
        if key=='H':
            for p,a in [(5,70),(5,50),(8,70)]:
                wt,den=old.law(F(p,100),F(a,100))
                assert den*(N+1)<2**63 or max(wt)<2**63
                score=np.array(wt,dtype=np.int64)@violation.astype(np.int64)
                mismatch.append(dict(p=p,alpha=a,den=den,peak=int(score.max()),over=int((score>den*3//100).sum()),expected=sum(map(int,score))))
            assert np.all(actual<=clear)
            for title,valid in [('peak',diff>0),('switch',(ref<clear)&(actual==clear))]:
                if valid.any():
                    w,c=np.unravel_index(np.argmax(np.where(valid,diff,-1)),diff.shape)
                    examples[title]=witness(vis,hidden,i,w,c,H[c],ref,actual)
        if key in ('H','H2','H3'):
            branches[key]=(sent,risk)
            sw=(ref<clear)&(actual==clear)
            assert not np.any((ref==clear)&(actual<clear))
            # Per-input positive mass by word; only store nonzero atoms.
            ws,cs=np.nonzero(diff>0)
            d,v,b=hidden[0]
            flags=active[cs].astype(np.uint8)+2*sw[ws,cs].astype(np.uint8)+4*(v[cs]>=1.45)+8*(d[cs]>=8)
            components[key]=((diff[ws,cs]*1000),weight[ws],flags,cs)
    up=down=0
    arrays={}
    for rule,shares in [('H',(np.full(N,7),0,0)),('R',(np.full(N,2),2,3)),('L',(5-h,2,h))]:
        cost=np.zeros(N,np.int64)
        risk=np.zeros_like(cost)
        peak=np.zeros_like(cost)
        vals=[]
        for s,(k,(c,w)) in zip(shares,branches.items(),strict=True):
            cost+=s*c
            risk+=s*w
            peak=np.maximum(peak,np.where(s,w,0))
            delta_ms,pr,flags,cs=components[k]
            portion=np.broadcast_to(s,(N,))[cs]*pr
            keep=portion>0
            vals.append((delta_ms[keep],portion[keep],flags[keep]))
        table[rule]=perf(None,lo,risk,cost,peak,active)
        if rule=='L':
            up=int((risk>7*branches['H'][1]).sum())
            down=int((risk<7*branches['H'][1]).sum())
        values,masses,flags=(np.concatenate(x) for x in zip(*vals))
        assert masses[values>20].sum()==risk.sum()
        # Collapse identical atoms separately by active, action, speed, distance.
        order=np.lexsort((values,flags))
        values,masses,flags=values[order],masses[order],flags[order]
        indices=np.flatnonzero(np.r_[True,(values[1:]!=values[:-1])|(flags[1:]!=flags[:-1])])
        arrays[rule+'d']=values[indices]
        arrays[rule+'w']=np.add.reduceat(masses,indices)
        arrays[rule+'f']=flags[indices]
    table['E']=table['H']
    for rule,col in [('early','early'),('timely','timely'),('H','exact'),('H2','H2'),('H3','H3'),('L','L'),('R','R'),('E','bounded')]:
        assert table[rule]['cost7']==int(check[col+'_count7'])
        assert table[rule]['risk7']==int(check[col+'_risk7'])
    with (out/'cache'/f'tail-{i:02}.npz').open('xb') as f:np.savez_compressed(f,**arrays)
    counts=np.bincount(4*(hidden[0][1]>=1.45)+8*(hidden[0][0]>=8),minlength=13)
    record=dict(batch=i,seed=seed(i),active=int(active.sum()),table=table,overlap=counts[::4].tolist(),peak=examples,
      mismatch=mismatch,H_to_L_up=up,H_to_L_down=down,queries=on['queries'],joint=on['joint'],
      masks=old_data['digest'],brakes=int((weight@(ref<clear).astype(np.int64)).sum()))
    save(out/'batches'/f'{i:02}.json',record)
    return i

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('output',type=Path)
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--end',type=int,default=64)
    args=parser.parse_args()
    out=args.output.resolve()
    assert 0<=args.start<args.end<=64
    (out/'cache').mkdir(exist_ok=True,parents=True)
    if not (out/'calibration.json').exists():train(out)
    with ProcessPoolExecutor(args.jobs) as pool:
        for i in pool.map(batch,[(out,i) for i in range(args.start,args.end)]): print('PASS',i,flush=True)
