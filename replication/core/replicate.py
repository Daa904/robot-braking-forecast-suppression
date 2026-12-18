"""From raw seeds to decisions, word probabilities and group outcomes.
A35/39/41/53/54. The legacy generator and geometry are kept under legacy/.
No project paths are imported. All decisions precede outcome evaluation.
"""
from pathlib import Path
from hashlib import sha256
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import chain
from fractions import Fraction
from argparse import ArgumentParser
import sys,csv,json,math
import numpy as np
import traffic as sim
PATH=Path(__file__).resolve().parent
sys.path[:0]=[str(PATH/'src'),str(PATH/'legacy')]
import trigger as old
from revision18 import selector as pick,finite as cert,team_mass as tm,bitmap as bm,terminal
DATA=PATH/'data'
SEEDS={35:12100000139,39:12400000177,41:12900000221,53:15000000443,54:15300000481}
DATES=(2.2560000000000002,2.656,3.056,3.4560000000000004,3.8560000000000003,4.256)
STD=('std256','std512','std1024')
TESTS=STD+('hidden','seen','wide','noisy','rare','frequent','early','late')
BANK=tuple(terminal.VARIANTS)
assert __debug__ and tuple(old.wt)==cert.MASS and old.DEN==tm.D

def read(name):
    with (DATA/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def identity(raw):
    h=sha256()
    for arr in (*raw[0],*raw[1:]):h.update(np.asarray(arr,dtype='<f8').tobytes())
    return h.hexdigest()

def schedules(vis,entries,single):
    on=Counter()
    after=Counter()
    box,p,y,f=vis
    rows=[]
    for i,rec in enumerate(entries):
        def prefix(n):
            return cert.rational((tuple(float(x[i]) for x in box),float(p[i]),
                  tuple(map(float,y[:n,i])),tuple(map(float,f[:n,i]))),n)
        (z,x,u),h,d=pick.choose(rec,prefix,on,after)
        if single:
            tests=[]
            for clocks in [tuple(t&((1<<j)-1) for j,t in enumerate(rec[2:8])),rec[8:14]]:
                mask=0
                for j in cert.BITS[rec[1]]:
                    if not old.fast(rec[1],clocks,(2<<j)-1,mask):mask+=1<<j
                tests.append(mask)
            rows.append((*tests,z,x,u,h,*d))
        else:rows.append((x,u,z,h,d[-1]))
    return np.array(rows,dtype=np.uint8),on

def points(vis,hidden,goals=None):
    x,delivered,clearance=hidden
    _,p,y,f=vis
    if goals is None:goals=y
    z=np.maximum(delivered,sim.first(*x,goals))
    cap=np.minimum(clearance,sim.first(*x,p))
    return z,cap

def event(diff):
    assert diff.min()>=0 and np.min(np.abs(diff-.020))>1.e-9
    return diff>.020

def mix(items,h):
    a,x,y=items
    return 2*x+3*y+2*a,2*x+h*y+(5-h)*a

def single(study,i,seed):
    check=next(t for t in read('39-paired.csv') if int(t['seed'])==seed)
    assert int(check['batch'])==i
    vis,hidden=sim.generate(seed)
    ent=old.entries(vis)
    tab,on=schedules(vis,ent,True)
    earlier,later,H,X,Y,h,*d=tab.T
    h=h.astype(np.int64)
    E=old.select(vis,ent)[0][-1]
    full=np.vstack((earlier,later,E,H,X,Y,h.astype(np.uint8),*d))
    digest=sha256(full.tobytes()).hexdigest()
    item=json.loads((DATA/'39-checks.json').read_bytes())[str(seed)]
    assert digest==item['digest'],(study,i,digest,item['digest'])
    assert int(d[-1].sum())==int(check['minimum'])
    for key,label in [('queries','positions'),('joint','joint'),('conjunctions','systems'),('peak','max_systems')]:
        assert on[key]==int(check[label]),(study,i,key,on[key],check[label])
    for j,mi in enumerate(d):
        counts=old.POP[full[3:6]&((2<<j)-1)].astype(np.int64)
        R,L=mix(counts,h)
        assert (R<=12*mi).all() and (L<=12*mi).all() and (counts>=mi).all()
        assert (counts[0]<=2*mi).all() and (np.minimum(R,L)>=7*mi).all()
    z,cap=points(vis,hidden)
    ref=old.activation(z,cap,np.array([t[0] for t in ent],dtype=np.uint8))
    words=np.stack([event(old.activation(z,cap,t)-ref) for t in full[:6]]).astype(np.int64)
    numbers=old.POP[full[:6]].astype(np.int64)
    combos=dict(zip(('early','timely','bounded','exact','H2','H3'),zip(7*numbers,7*words),strict=True))
    combos.update(zip(('R','L'),zip(mix(numbers[3:],h),mix(words[3:],h)),strict=True))
    for label,(cost,matrix) in combos.items():
        freq=matrix.sum(axis=1).tolist()
        assert int(cost.sum())==int(check[label+'_count7'])
        assert sum(m*v for m,v in zip(cert.MASS,freq))==int(check[label+'_risk7'])
        if study==35 and label not in ('early','timely'):
            base={'bounded':'E','exact':'H'}.get(label,label)
            assert freq==item[base]
    return {'cases':len(ent),'H':int(numbers[3].sum()),'opt':int(d[-1].sum()),
            'L7':int(combos['L'][0].sum()),'calls':on['queries'],'joint':on['joint']}

def scene(seed,case):
    raw,(x,jitter,release)=sim.generate(seed,16384,case)
    return raw,(x,jitter,release),identity(raw)

def group(inputs,m):
    raw,(state,jitter,free),fingerprint=inputs
    box,p,y,priority=raw
    ids=np.arange(16384).reshape(32,512)[:,:m].ravel()
    rank=priority[:,:,:m]
    p=p[ids]
    y=y[:,ids]
    box=tuple(v[ids] for v in box)
    f=np.broadcast_to(np.array(DATES)[:,None],y.shape)
    slots=(8192-m-(m+7)//8)//64
    need=(y>p).reshape(6,32,m)
    # Rank requests alone. New order among the nonrequests does not affect a grant.
    order=np.argsort(np.where(need,rank,2.),kind='stable')
    admitted=np.argsort(order,kind='stable')<slots
    admitted&=need
    mask=admitted.reshape(6,-1)
    assert np.all(mask.reshape(6,32,m).sum(2)==np.minimum(need.sum(2),slots))
    vis=(box,p,np.where(mask,y,p),f)
    truth=(tuple(v[ids] for v in state),f+jitter[:,ids],free[ids])
    return vis,truth,y,mask,slots

def mask64(ev):
    return np.ascontiguousarray(np.packbits(ev.T,axis=1,bitorder='little')).view('<u8').ravel()

def compare(x,y,tag):
    if isinstance(y,float):
        assert abs(x-y)<=1.e-14,(tag,x,y)
    else:assert x==y,(tag,x,y)

def fleet(i,seed):
    inputs=scene(seed,'std1024')
    expected=json.loads((DATA/'41-checks.json').read_bytes())[i]
    assert expected['seed']==seed and expected['hash']==inputs[-1],(seed,inputs[-1],expected['hash'])
    for m in (128,256,512):
        vis,hidden,y,admitted,slots=group(inputs,m)
        tab,_=schedules(vis,old.entries(vis),False)
        saved=expected[str(m)]
        assert sha256(admitted.tobytes()+tab.tobytes()).hexdigest()==saved['masks']
        z,cap=points(vis,hidden,y)
        sent=np.dot(old.BIT,admitted)
        orig=np.dot(old.BIT,y>vis[1])
        keys=admitted[0].astype(np.uint8)+2*admitted[1]
        action=[old.activation(z,cap,k) for k in (*tab.T[:3],sent)]
        for ref,bench in [('same',action[-1]),('unlim',old.activation(z,cap,orig))]:
            ws=[mask64(event(v-bench)) for v in action]
            for j in range(32):
                sl=slice(j*m,j*m+m)
                X,Y,H,A=[v[sl].tolist() for v in ws]
                h=tab[sl,3].tolist()
                ph,hi,hc=tm.deterministic(H)
                pa,ai,ac=tm.deterministic(A)
                total,ii,li,ic,lc=tm.aggregate(list(zip(X,Y,H,h)),keys[sl].tolist())
                got=[7*pa,7*ph,total,*map(float,[ai,ac,hi,hc,ii,ic,li,lc])]
                test=saved[ref][j]
                assert len(got)==len(test)
                for q,v in enumerate(got):compare(v,test[q],(seed,m,ref,j,q))
    return {'groups':96,'pairs':32*(128+256+512)}

def pick_last(fees,kind,quiet):
    # Independent implementation: choose the base cardinality then search feasible
    # exchanges towards a smaller number of high-mark omissions.
    order=sorted(fees,key=lambda j:(fees[j],j))
    spent=0
    n=0
    for j in order:
        if spent+fees[j]>bm.CAP:break
        n+=1
        spent+=fees[j]
    if kind=='Base':return set(order[:n])
    if kind=='Tie':return set(sorted(order,key=lambda j:(fees[j],j not in quiet))[:n])
    cheap=[j for j in order if j in quiet]
    dear=[j for j in order if j not in quiet]
    count=len(set(order[:n])&quiet)
    bill=spent
    while count<min(n,len(cheap)):
        bill+=fees[cheap[count]]-fees[dear[n-count-1]]
        if bill>bm.CAP:break
        count+=1
    return set(cheap[:count]+dear[:n-count])

def scramble(fees,live,quiet,tickets):
    out=set()
    tiers={}
    for j in fees:tiers.setdefault((fees[j],j in live),[]).append(j)
    for js in tiers.values():
        for new,other in zip(sorted(js),sorted(js,key=lambda j:(tickets[j],j))):
            if other in quiet:out.add(new)
    return out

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
    tickets=np.random.default_rng([seed,5317]).random((32,512))
    charts={k:previous.copy() for k in BANK}
    for j in range(32):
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
            ref=test['rows'][j][tag]
            assert cost==ref[1] and cost<=bm.CAP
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
        for j in range(32):
            sl=slice(m*j,m*(j+1))
            target=test['rows'][j][tag]
            total=int(old.POP[choices[sl]].sum())
            tally,ind,common=tm.deterministic(these[sl])
            assert total==target[0] and tally==target[2],(label,j,tag,total,tally,target)
            assert common<=Fraction(tally,tm.D)<=Fraction(target[1],bm.UNIT)
            assert ind<=Fraction(tally,tm.D)
            compare(float(ind),target[3],(label,j,tag))
            compare(float(common),target[4],(label,j,tag))
    return int(old.POP[charts['Base']].sum())

def endgame(study,i,seed):
    rep=scene(seed,'std1024')
    records=json.loads((DATA/f'{study}-batches/{i:02d}.json').read_bytes())
    assert records['seed']==seed
    counter=Counter()
    for label,record in records['tests'].items():
        inputs=rep if label in STD+('early','late') else scene(seed,label)
        counter[label]=terminal_case(study,i,seed,label,inputs,record)
    assert set(counter)==(set(TESTS) if study==54 else {'std1024'})
    return counter

def batch(args):
    study,i=args
    seed=SEEDS[study]+200003*i
    if study in (35,39):return single(study,i,seed)
    if study==41:return fleet(i,seed)
    return endgame(study,i,seed)

def run(which,ids,jobs):
    for study in which:
        total=Counter()
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for j,data in enumerate(pool.map(batch,[(study,k) for k in ids])):
                total.update(data)
                if j in (0,15,31,47):print('checked',study,j+1,'of',len(ids),flush=True)
        print('PASS',study,len(ids),'batches',dict(total),flush=True)
        if ids==list(range(64)):
            if study==35:assert total['opt']==482433 and total['H']==482856 and total['L7']==483841*7
            if study==39:assert (total['joint'],total['calls'])==(3697,621104)
            if study==53:assert total['std1024']==998784
            if study==54:assert tuple(total[t] for t in STD)==(292095,589147,998523)

if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--all',action='store_true')
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--studies',type=int,nargs='+',choices=SEEDS,default=list(SEEDS))
    args=parser.parse_args()
    run(args.studies,list(range(64)) if args.all else [0],args.jobs)
