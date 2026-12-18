"""Rebuild entries from paired arrays. Uses only the data folder in this zip."""
from pathlib import Path
from statistics import fmean,stdev
from fractions import Fraction as F
from functools import lru_cache
import math,csv,json,sys
import numpy as np
DATA=Path(__file__).resolve().parent/'data'

def read(f):
    with (DATA/f).open(encoding='utf-8-sig',newline='') as handle:return list(csv.DictReader(handle))
def near(x,y,tol=2e-10):
    assert math.isclose(float(x),float(y),abs_tol=tol,rel_tol=tol),(x,y)

@lru_cache(None)
def t_value(k):
    # Independently invert the t law at df=63 by integrating cos(theta)^62.
    def area(a):
        c,s=math.cos(a),math.sin(a)
        curr=a
        for r in range(2,63,2):curr=(s*c**(r-1)+(r-1)*curr)/r
        return curr
    lo,hi=0.,8.
    total=area(math.pi/2)
    for _ in range(67):
        m=(lo+hi)/2
        if area(math.atan(m/math.sqrt(63)))<total*(1-.05/k):lo=m
        else:hi=m
    return (lo+hi)/2

def interval(vals,k,entry,field,draws=None,prefix=''):
    assert len(vals)==64 and int(entry['df'])==63
    critical=t_value(k)
    mean=fmean(vals)
    se=stdev(vals)/8
    near(critical,entry['critical' if 'critical' in entry else 't'])
    near(mean,entry[field])
    near(se,entry['se'])
    near(mean-se*critical,entry[prefix+'low'])
    near(mean+se*critical,entry[prefix+'high'])
    if draws is not None:
        # Chunk the percentile calculation without changing the random stream.
        a=np.asarray(vals,dtype=float)
        means=np.concatenate([a[x].mean(axis=1) for x in np.array_split(draws,20)])
        for q,key in [(.025/k,'low'),(1-.025/k,'high')]:
            near(np.quantile(means,q),entry[prefix+'bootstrap_'+key])

def check35(all_rows):
    d={(int(r['batch']),r['arm']):r for r in read('35-paired-batches.csv')}
    b=np.random.default_rng(12200000151).integers(0,64,(50000,64)) if all_rows else None
    items=read('35-intervals.csv')
    assert len(items)==8 and len(d)==384
    for line in items:
        t,u=line['pair'].split('-')
        def per(j,n):
            rec=d[j,n]
            assert int(rec['seed'])==12100000139+j*200003
            assert int(rec['unit'])==260642000000
            v=int(rec['count7']) if line['metric']=='sent' else F(int(rec['risk7']),int(rec['unit']))
            return v*F(1000,7*8192)
        a=[per(j,t)-per(j,u) for j in range(64)]
        assert sum(a)/64==F(line['exact'])
        interval(list(map(float,a)),8,line,'per1000',b)

def check41(all_rows):
    lines=read('41-batch.csv')
    b=np.random.default_rng(13000000223).integers(0,64,(50000,64)) if all_rows else None
    tests=read('41-intervals.csv')
    assert len(tests)==4
    for item in tests:
        vals=[float(r[item['coordinate']]) for r in lines if r['sample']=='fresh' and r['ref']==item['ref'] and r['robots']=='1024']
        interval(vals,4,item,'raw_mean',b,'raw_')
        near(item['mean'],1-fmean(vals) if item['coordinate']=='B_none' else fmean(vals))

def terminal(id,all_rows):
    batches=[json.loads((DATA/f'{id}-batches/{i:02d}.json').read_bytes()) for i in range(64)]
    family=36 if id==53 else 176
    items=read(f'{id}-contrasts.csv')
    assert len(items)==family
    draws=None
    if all_rows:
        if id==53:draws=np.random.default_rng(15100000461).integers(0,64,(50000,64))
        else:draws=np.random.default_rng(15400000493).integers(0,64,(200000,64),dtype=np.int16)
    for line in items:
        name=line.get('test','std1024')
        key=line['prefix']
        pairs=[]
        for rec in batches:
            rows=rec['tests'][name]['rows'] if key=='Last' else rec['other'][key]
            assert len(rows)==32
            opts=list(rows[0])
            x,y=next((x,y) for x in opts for y in opts if x+'-'+y==line['contrast'])
            col=3 if line['law']=='ind' else 4
            for row in rows:
                assert len({v[0] for v in row.values()})==1
                assert row['Base'][1]==row['Tie-C'][1]==row['Tie-K'][1]
                pairs.append((row[x][col],row[y][col]))
        assert len(pairs)==2048
        raw=[100*(x-y) for x,y in pairs]
        by=[fmean(raw[j:j+32]) for j in range(0,len(raw),32)]
        near(line['mean_x_pct'],100*fmean(x for x,y in pairs))
        near(line['mean_y_pct'],100*fmean(y for x,y in pairs))
        assert [int(line[x]) for x in ('better','same','worse')]==[sum(v<0 for v in raw),raw.count(0.),sum(v>0 for v in raw)]
        interval(by,family,line,'mean_pp',draws)

def webots():
    # Reweight the archived event and tick entries, not raw GPS or new simulation.
    def prob(w):
        prev=None
        v=F(1)
        for j in range(6):
            m=F(1,20) if prev is None else F(7,10) if prev else F(3,190)
            prev=w>>j&1
            v*=m if prev else 1-m
        return v
    p=list(map(prob,range(64)))
    assert sum(p)==1 and p[31]==F(7203,2000000)
    for n in (33,34):
        table=read(f'webots{n}/pairs.csv')
        data={(r['policy'],int(r['link']),int(r['mask'])):r for r in table}
        assert len(table)==len(data)==(2048 if n==33 else 3072)
        checks=read(f'webots{n}/risk.csv')
        summary=json.loads((DATA/f'webots{n}/summary.json').read_bytes())
        event={}
        sampled={}
        nforecast={}
        for (key,j,w),row in data.items():
            ref=data[('A' if n==33 else key[0]+'A'),j,w]
            delay=F(row['exact_ms' if n==33 else 'exact_gap_ms'])
            ticks=int(row['first_drop_tick'])-int(ref['first_drop_tick'])
            assert delay>=0 and ticks>=0
            near(delay,1000*(float(F(row['brake_s']))-float(F(ref['brake_s']))))
            assert row['permission_tick']==ref['permission_tick']
            event[key,j,w]=int(delay>20)
            sampled[key,j,w]=int(ticks>1)
            nforecast[key,j]=nforecast.setdefault((key,j),row['sent'].count('1'))
            assert nforecast[key,j]==int(row['forecasts']) and len(row['sent'])==6
        if n==33:
            assert len(checks)==48
            for row in checks:
                key,j=row['policy'],int(row['link'])
                h=int(summary['prefixes'][j]['L_weight'])
                def mixture(terms):
                    if key in terms:return terms[key]
                    r=3 if key=='R' else h
                    return (2*terms['H2']+r*terms['H3']+(5-r)*terms['H'])/F(7)
                def value(source):
                    return mixture({k:sum(proba*source[k,j,w] for w,proba in enumerate(p)) for k in ['A','H','H2','H3']})
                assert F(row['count'])==mixture({k:nforecast[k,j] for k in ['A','H','H2','H3']})
                assert F(row['prob'])==value(event)
                near(row['sampled_1000'],1000*value(sampled))
        else:
            assert len(checks)==6
            for row in checks:
                key=row['policy']
                def union(src):
                    return sum(p[w] for w in range(64) if any(src[key,j,w] for j in range(8)))
                assert F(row['exact_common'])==union(event)
                near(row['sample_pct'],100*union(sampled))
                assert int(row['forecasts'])==sum(nforecast[key,j] for j in range(8))
                assert int(row['payload_B'])==48+6+48*64+16*8
    print('PASS Webots event-table replay, 5120 link-word records and 54 risks',flush=True)

if __name__=='__main__':
    assert __debug__
    all_rows='--all' in sys.argv
    webots()
    check35(all_rows)
    check41(all_rows)
    for id in (53,54):terminal(id,all_rows)
    print('PASS 224 batch intervals, df 63, critical values',list(map(t_value,(8,4,36,176))),'bootstrap',all_rows,flush=True)
