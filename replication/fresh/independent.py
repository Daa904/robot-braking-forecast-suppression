"""A59 computational cross-check from raw seeds, without the project loader."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from decimal import Decimal as D,localcontext
import sys,argparse,json,csv
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'core'))
from replicate import sim,identity,old,tm,cert,bm,DATES,STD,BANK,points,event,mask64,pick_last,scramble,compare

def scene(seed,case):
    raw,(x,jitter,release)=sim.generate(seed,1024,case)
    return raw,(x,jitter,release),identity(raw)

def group(inputs,m):
    raw,(state,jitter,free),fingerprint=inputs
    box,p,y,priority=raw
    ids=np.arange(1024).reshape(2,512)[:,:m].ravel()
    rank=priority[:,:,:m]
    p=p[ids]
    y=y[:,ids]
    box=tuple(v[ids] for v in box)
    f=np.broadcast_to(np.array(DATES)[:,None],y.shape)
    slots=(8192-m-(m+7)//8)//64
    need=(y>p).reshape(6,2,m)
    # Rank requests alone. New order among the nonrequests does not affect a grant.
    order=np.argsort(np.where(need,rank,2.),kind='stable')
    admitted=np.argsort(order,kind='stable')<slots
    admitted&=need
    mask=admitted.reshape(6,-1)
    assert np.all(mask.reshape(6,2,m).sum(2)==np.minimum(need.sum(2),slots))
    vis=(box,p,np.where(mask,y,p),f)
    truth=(tuple(v[ids] for v in state),f+jitter[:,ids],free[ids])
    return vis,truth,y,mask,slots

def terminal_case(study,i,seed,label,inputs,test):
    m=int(label[3:])//2 if label in STD else 512
    vis,hidden,y,admitted,slots=group(inputs,m)
    assert test['raw']==inputs[-1] and test['grants']==sha256(admitted.tobytes()).hexdigest(),(seed,label)
    assert slots==test['slots'] and 6*(m+(m+7)//8+slots*64)+16*m==test['used']
    box,p,limited,f=vis
    # Admission is already fixed. Before round 6 send all admitted active rises.
    entries=old.entries((box,p,y,f))
    previous=np.dot(old.BIT,admitted)&np.array([x[1]&31 for x in entries],dtype=np.uint8)
    mid=tuple((a+b)/2 for a,b in zip(box[::2],box[1::2]))
    before=sim.first(*mid,p)
    action=np.maximum(f[5]+.045,sim.first(*mid,y[5]))+.02
    marks={'K':before<=action,'C':np.minimum(before,y[5]-1.14+{'early':-.4,'late':.4}.get(label,0.))<=action}
    tickets=np.random.default_rng([seed,5317]).random((2,512))
    charts={k:previous.copy() for k in BANK}
    for j in range(2):
        start=m*j
        active=set()
        fees={}
        for local in np.nonzero(admitted[5,start:start+m])[0].tolist():
            col=start+local
            rec=entries[col]
            fees[local]=0
            if rec[1]&32:
                active.add(local)
                guard=int(previous[col])&rec[7]
                fees[local]=bm.tariff(cert.BAD[5][guard])
        flags={k:{e for e in fees if e not in active or v[start+e]} for k,v in marks.items()}
        flags['S']=scramble(fees,active,flags['C'],tickets[j])
        count=None
        for tag in BANK:
            mode,_,col=tag.partition('-')
            omit=pick_last(fees,mode,flags[col or 'C'])
            assert count is None or len(omit)==count
            count=len(omit)
            cost=sum(fees[e] for e in omit)
            ref=test['rows'][j]['Last'][tag]
            assert cost==ref[1] and cost<=bm.CAP
            selected=flags[col or 'C']
            high=omit-selected
            own=[mode,cost,len(high),sum(fees[k] for k in high)]
            assert own==test['own_proxy'][j*len(BANK)+list(BANK).index(tag)]
            charts[tag][[start+e for e in fees if e not in omit]]|=32
    # No physical state, delivery jitter, or realized release enters the selection.
    z,cap=points(vis,hidden)
    sent=np.dot(old.BIT,admitted)
    full=old.activation(z,cap,sent)
    suppressed=old.activation(z,cap,previous)
    ev=mask64(event(suppressed-full))
    send6=old.activation(z,cap,previous|(sent&32))
    assert not event(send6-full).any()
    for tag,choices in charts.items():
        assert not (choices&~sent).any()
        if 'decisions' in test:assert sha256(choices.tobytes()).hexdigest()==test['decisions'][tag],(seed,tag,label)
        these=np.where(choices&32,np.uint64(0),ev).tolist()
        for j in range(2):
            sl=slice(m*j,m*(j+1))
            target=test['rows'][j]['Last'][tag]
            total=int(old.POP[choices[sl]].sum())
            tally,ind,common=tm.deterministic(these[sl])
            assert total==target[0] and tally==target[2],(label,j,tag,total,tally,target)
            assert common<=Fraction(tally,tm.D)<=Fraction(target[1],bm.UNIT)
            assert ind<=Fraction(tally,tm.D)
            assert float(ind)==target[3]
            assert float(common)==target[4]
    return int(old.POP[charts['Base']].sum())

def run(j):
    seed=17300000533+200003*j
    spec=json.loads((ROOT/f'batches/{j:04d}.json').read_bytes())
    assert seed==spec['seed']
    inputs=scene(seed,'std1024')
    return [terminal_case(59,j,seed,label,inputs,spec['tests'][label]) for label in STD]

def invert():
    with (ROOT/'intervals.csv').open() as fp:
        intervals=list(csv.DictReader(fp))
    assert len(intervals)==18
    keys=[(x['robots'],x['first'],x['second'],x['law']) for x in intervals]
    assert len(set(keys))==18
    with localcontext() as ctx:
        ctx.prec=72
        ds={k:[] for k in keys}
        for j in range(1024):
            r=json.loads((ROOT/f'batches/{j:04d}.json').read_text(),parse_float=lambda s:D.from_float(float(s)))
            for k in keys:
                robots,first,second,law=k
                i={'ind':3,'common':4}[law]
                vals=r['tests']['std'+robots]['rows']
                dx=sum((v['Last'][first][i]-v['Last'][second][i])*50 for v in vals)
                ds[k].append(dx)
        for k,r in zip(keys,intervals,strict=True):
            series=ds[k]
            assert all(abs(v)<=3 for v in series)
            assert abs(D(r['mean_pp'])-sum(series)/1024)<=D('5.1e-11')
            for sign,field in ((1,'low'),(-1,'high')):
                product=D(1)/720
                for v in series:product*=3+sign*v
                limit=product**(D(1)/1024)-3
                assert D(r[field])*sign<=limit<D(r[field])*sign+D('0.00001')
    print('PASS 18 paired means and 36 directed limits by 72-digit arithmetic',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--all',action='store_true')
    parser.add_argument('--jobs',type=int,default=2)
    cli=parser.parse_args()
    invert()
    ids=list(range(1024)) if cli.all else [0,511,1023]
    with ProcessPoolExecutor(max_workers=cli.jobs) as workers:
        results=list(workers.map(run,ids,chunksize=8))
    totals=np.asarray(results).sum(0).tolist()
    if cli.all:
        with (ROOT/'absolute.csv').open() as fp:
            ref=[int(r['forecasts']) for r in csv.DictReader(fp) if r['rule']=='Base']
        assert ref==totals
    print('PASS A59',len(ids),'independent seed replays, 3 sizes, seven decision digests, costs and word risks',totals)
