"""Summarize without changing the design tolerance. All delay atoms carry integer mass."""
from common import *
from matched import D,TOTAL,SHARES
from fractions import Fraction
from collections import Counter
def quant(v,w,den):
    assert np.all(v>0) and w.sum()<=den
    idx=np.argsort(v)
    sums=np.cumsum(w[idx])+(den-int(w.sum()))
    def q(t):
        k=(t*int(den)+999)//1000
        if den==0:return None
        if k<=den-int(w.sum()): return 0.
        return float(v[idx[np.searchsorted(sums,k)]])
    return dict(p95=q(950),p99=q(990),p999=q(999),peak=float(v.max(initial=0)))
def summarize(source,target):
    rows=[load(source/'batches'/f'{i:02}.json') for i in range(64)]
    assert [r['seed'] for r in rows]==list(map(seed,range(64)))
    a=sum(r['active'] for r in rows)
    n=N*64
    assert a==181991
    den=TOTAL*n
    changes=sum(r['H_to_L_up'] for r in rows)
    assert changes==130
    assert sum(r['queries'] for r in rows)==619518 and sum(r['joint'] for r in rows)==3726
    totalA=sum(r['table']['A']['cost7'] for r in rows)
    policies=[]
    for key in ['A','D14','Dfit','G2','early','timely','E','H','H2','H3','R','L']:
        records=[r['table'][key] for r in rows]
        def col(k):return sum(t[k] for t in records)
        def peak(k):return max(t[k] for t in records)
        row=dict(rule=key,per1000=col('cost7')*1000/(7*n),saving_pct=100*(1-col('cost7')/totalA),
          late_per1000=col('risk7')*1000/den,over=col('over'),peak_pct=peak('peak7')*100/TOTAL,
          worst_branch_over=col('branch_over'),worst_branch_pct=peak('branch_peak')*100/D,
          matches=col('hits'),positive_minima=a,max_ratio=peak('max_ratio'),sends_on_zero=col('at_zero')/7,
          sent7=col('cost7'),risk7=col('risk7'))
        print(key,*[round(x,6) for x in list(row.values())[1:12]])
        policies.append(row)
    putcsv(target/'baseline.csv',policies)
    pairs=[]
    for r in rows:
        h,l=r['table']['H'],r['table']['L']
        pairs.append(dict(batch=r['batch'],seed=r['seed'],sends_per1000=(l['cost7']-h['cost7'])*1000/(7*N),
                      avoided_per_million=(h['risk7']-l['risk7'])*1e6/(TOTAL*N),risk_up=r['H_to_L_up'],risk_down=r['H_to_L_down']))
    putcsv(target/'differences.csv',pairs)
    mismatch=[]
    prev=rep.read('35-aggregate.csv')
    for j in range(3):
        vals=[r['mismatch'][j] for r in rows]
        p,al,mass=[vals[0][k] for k in ('p','alpha','den')]
        over=sum(t['over'] for t in vals)
        peak=max(t['peak'] for t in vals)/mass
        late=sum(t['expected'] for t in vals)*1000/(mass*n)
        ref=next(t for t in prev if t['name']=='H' and int(t['p'])==p and int(t['alpha'])==al)
        assert int(ref['over'])==over and abs(float(ref['peak'])-peak)<1e-13 and abs(float(ref['risk_per1000'])-late)<1e-12
        mismatch.append(dict(p_pct=p,alpha_pct=al,over=over,peak_pct=100*peak,late_per1000=late))
    putcsv(target/'mismatch.csv',mismatch)
    tails=[]
    strata=[]
    for rule in 'HRL':
        arr=[]
        for i in range(64):
            with np.load(source/'cache'/f'tail-{i:02}.npz',allow_pickle=False) as z:
                arr.append(tuple(z[rule+k] for k in 'dwf'))
        v,w,f=map(np.concatenate,zip(*arr))
        assert w.sum()<den and np.all(w>0)
        for group,valid,size in [('all',f>=0,n),('active',f&1>0,a)]:
            scale=size*TOTAL
            q=quant(v[valid],w[valid],scale)
            rec=dict(rule=rule,population=group,n=size,**q)
            for t in [10,20,40,100,250]:
                assert np.min(abs(v-t))>1e-9
                rec['gt%d_per1000'%t]=int(w[valid&(v>t)].sum())*1000/scale
            if group=='all':assert abs(rec['gt20_per1000']-next(p['late_per1000'] for p in policies if p['rule']==rule))<1e-14
            def conditional(sel,label):
                x,y=v[sel],w[sel]
                m=int(y.sum())
                rec[label+'_per1000']=m*1000/scale
                rec[label+'_mean_ms']=float(np.average(x,weights=y)) if m else None
                rec.update({label+'_'+k:z for k,z in quant(x,y,m).items()})
            conditional(valid,'positive')
            conditional(valid&(v>20),'late')
            conditional(valid&((f&2)>0),'switch')
            rec['late_switch_per1000']=int(w[valid&((f&2)>0)&(v>20)].sum())*1000/scale
            if group=='all':
                rec['switch_per1000_ref_brakes']=int(w[(f&2)>0].sum())*1000/(7*sum(r['brakes'] for r in rows))
            else:rec['switch_per1000_ref_brakes']=None
            tails.append(rec)
        for c in range(4):
            count=sum(r['overlap'][c] for r in rows)
            mask=((f>>2)==c)&(v>250)
            strata.append(dict(rule=rule,speed='high' if c%2 else 'low',distance='far' if c>=2 else 'near',
                n=count,gt250_per_million=int(w[mask].sum())*1e6/(count*TOTAL),share=int(w[mask].sum())/int(w[v>250].sum())))
    putcsv(target/'tails.csv',tails)
    putcsv(target/'strata.csv',strata)
    save(target/'witnesses.json',{k:max((r['peak'][k] for r in rows if k in r['peak']),key=lambda item:item['delay_ms']) for k in ['peak','switch']})
    print('PASS conditional outcomes, thresholds, mismatch and pairing')
if __name__=='__main__':summarize(*map(Path,sys.argv[1:]))
