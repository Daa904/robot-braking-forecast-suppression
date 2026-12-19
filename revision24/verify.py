"""Offline verification for the v1.2.0 extension. Standard library unless --all is given."""
import argparse,csv,hashlib,json,math
from fractions import Fraction as F
from pathlib import Path

here=Path(__file__).resolve().parent
def load(stem):return json.loads((here/'results'/(stem+'.json')).read_bytes())
def old(name):
    with (here.parent/name).open(encoding='utf-8-sig',newline='') as file:return list(csv.DictReader(file))
def verify_files():
    expected={}
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        sig,name=line.split('  ',1)
        assert name not in expected
        expected[name]=sig
        p=here/name
        assert p.resolve().is_relative_to(here) and hashlib.sha256(p.read_bytes()).hexdigest()==sig,name
    assert len(expected)==12
    print('PASS revision24 manifest',len(expected),'files')
def close(a,b):
    assert math.isclose(float(a),float(b),abs_tol=1e-11,rel_tol=1e-12),(a,b)

def table():
    from verify_table import solve
    from bounded import check
    t=load('six-cert')
    assert solve()==t['histogram']
    assert [t[k] for k in ('raw','distinct','pairs')]==[1087545,18515,12395]
    for r in t['rows']:
        a=r['h']
        tuples=[(x,y,z) for h,x,y,z,n in t['histogram'] if h==a]
        assert sum(n for h,x,y,z,n in t['histogram'] if h==a)==r['pairs']
        assert r['max_H']==max(v[2] for v in tuples)
        assert r['max_R7']==max(2*x+3*y+2*z for x,y,z in tuples)
        assert r['max_L7']==max(2*x+a*y+(5-a)*z for x,y,z in tuples)
        front=[list(v) for v in tuples if not any(v!=u and all(i<=j for i,j in zip(v,u)) for u in tuples)]
        assert sorted(front)==r['frontier']
    print('PASS Table I and the 12,395-pair histogram')
    check()

def calibration(used):
    t=load('fixed-dev')
    s=t['total']
    assert len(t['batches'])==8 and s['n']==65536
    for i,row in enumerate(t['batches']):
        k=row['seed']
        assert k==22700000819+200003*i and k not in used and row['n']==8192
        used.add(k)
    for key in s:assert s[key]==sum(b[key] for b in t['batches'])
    assert s['R7']==2*s['H2']+3*s['H3']+2*s['H']
    assert min(s['H2'],s['H3'])>s['H'] and t['positive_costs']
    q=F(s['L7']-7*s['H'],s['R7']-7*s['H'])
    assert F(t['q'])==q==F(71,173) and t['exact_match']
    assert q*s['R7']/7+(1-q)*s['H']==F(t['expected_sends'])==F(s['L7'],7)
    x,y=2*q/7,3*q/7
    assert [F(t[k]) for k in ('prob_H2','prob_H3','prob_H')]==[x,y,1-x-y]
    assert max(2-x,2+x/2-y,1+x+y)==F(t['worst_ratio'])==2-x
    assert json.loads((here.parent/'revision23/results/calibration.json').read_bytes())['chosen']['L_count7']==s['L7']
    print('PASS F calibration',q,'expected sends',t['expected_sends'],'ratio',2-x)

def check_rows(which,base,count,used):
    a=load('fixed-'+which)
    batches=load('fixed-'+which+'-rows')
    assert len(batches)==a['batches']==count and a['n']==count*8192
    c=a['cost_unit']
    d=a['risk_unit']
    assert c==1211 and d==c*260642000000
    assert a['positive']==sum(b['positive'] for b in batches)
    history=which=='history'
    if history:
        prior={(int(v['seed']),v['arm']):v for v in old('replication/core/data/35-paired-batches.csv')}
        earlier={v['rule']:v for v in old('revision23/results/tables/baseline.csv')}
    totals=a['results']
    assert set(totals)==set('A H H2 H3 R F L'.split())
    for i,b in enumerate(batches):
        s=b['seed']
        assert b['batch']==i and s==base+200003*i and s not in used and b['n']==8192
        used.add(s)
        t=b['outcome']
        assert set(t)==set(totals)
        for col,oldcol in [('sent','count7'),('mass','risk7')]:
            assert 173*t['F'][col]==71*t['R'][col]+102*t['H'][col]
            assert 7*t['R'][col]==2*t['H'][col]+2*t['H2'][col]+3*t['H3'][col]
            if history:
                for rule in ('H','H2','H3','R','L'):assert t[rule][col]==173*int(prior[s,rule][oldcol])
    for key in a['paired']:assert a['paired'][key]==sum(q['paired'][key] for q in batches)
    for label,r in totals.items():
        for k in batches[0]['outcome'][label]:
            reduce=max if k in ('peak','branch_peak','max_ratio_60') else sum
            assert r[k]==reduce(b['outcome'][label][k] for b in batches)
        close(r['per1000'],F(1000*r['sent'],a['n']*c))
        close(r['saving_pct'],100*(1-F(r['sent'],totals['A']['sent'])))
        close(r['late_per1000'],F(1000*r['mass'],a['n']*d))
        close(r['peak_pct'],F(100*r['peak'],d))
        close(r['worst_branch_pct'],F(100*r['branch_peak'],d))
        assert F(r['max_ratio'])==F(r['max_ratio_60'],60*c)
        assert r['over']==r['branch_over']==0 and 100*r['peak']<=100*r['branch_peak']<=3*d
        if label!='A':assert not r['zero_sends']
        if history and label!='F':
            for k in ('per1000','saving_pct','late_per1000','peak_pct','over','matches'):close(r[k],earlier[label][k])
        if label in ('R','L'):assert F(r['max_ratio'])<=F(12,7)
        if label=='F':assert F(r['max_ratio'])<=F(2280,1211)
    for key in ('H','R','F'):
        delta=a['delta']['L-'+key]
        close(delta['sends_per1000'],totals['L']['per1000']-totals[key]['per1000'])
        close(delta['avoided_per_million'],1000*(totals[key]['late_per1000']-totals['L']['late_per1000']))
        for field,col,sign in [('more_cost_batches','sent',1),('less_risk_batches','mass',-1)]:
            assert delta[field]==sum(sign*(b['outcome']['L'][col]-b['outcome'][key][col])>0 for b in batches)
    f=totals['F']
    print('PASS',which,a['n'],'F per 1000',round(f['per1000'],6),'late',round(f['late_per1000'],7),'peak %',round(f['peak_pct'],6))
    if history:
        assert round(f['per1000'],3)==922.735 and round(f['peak_pct'],3)==2.921
        assert F(f['max_ratio'])==F(2280,1211)
    return a
def derived(main):
    t=main['results']
    n=load('numbers')
    r=n['rates']
    H,L=t['H'],t['L']
    close(r['L_overhead_pct'],100*F(L['sent']-H['sent'],H['sent']))
    close(r['L_risk_drop_pct'],100*F(H['mass']-L['mass'],H['mass']))
    close(r['competitive_decrease_pct'],F(100,7))
    close(r['L_savings_pct'],L['saving_pct'])
    for k in ('H','R','L'):close(r['pct_matches'][k],F(t[k]['matches']*100,main['positive']))
    D70=next(s for s in old('revision23/results/tables/baseline.csv') if s['rule']=='Dfit')
    assert r['D70_over_n']==int(D70['over'])
    close(r['D70_over_pct'],F(100*r['D70_over_n'],main['n']))
    close(r['D70_minus_L_per1000'],float(D70['per1000'])-L['per1000'])
    row=next(v for v in old('revision23/results/tables/tails.csv') if v['rule']=='L' and v['population']=='all')
    for k,value in n['tail']['conditional_pct_above_ms'].items():
        close(value,100*float(row['gt'+k+'_per1000'])/float(row['gt20_per1000']))
    close(n['tail']['mean_when_late_ms'],row['late_mean_ms'])
    close(n['tail']['peak_ms'],row['peak'])
    for k,label,scale in [('sent','sends_per1000',1),('risk','avoided_per_million',-1000)]:
        v=next(v for v in old('replication/core/data/35-intervals.csv') if v['pair']=='L-H' and v['metric']==k)
        close(n['paired'][label]['mean'],scale*float(v['per1000']))
        for name,pre in [('paired_t',''),('bootstrap','bootstrap_')]:
            ends=sorted(scale*float(v[pre+q]) for q in ('low','high'))
            for x,y in zip(ends,n['paired'][label][name],strict=True):close(x,y)
    print('PASS H vs L, D70, paired intervals and conditional tails')
def main():
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--all',action='store_true',help='Regenerate 104 batches with NumPy')
    p.add_argument('--jobs',type=int,default=1)
    args=p.parse_args()
    if not 1<=args.jobs<=8:p.error('--jobs must be between 1 and 8')
    verify_files()
    table()
    used=set()
    calibration(used)
    history=check_rows('history',12100000139,64,used)
    check_rows('fresh',29100000637,32,used)
    derived(history)
    if args.all:
        import replay
        replay.run(args.jobs)
    print('PASS v1.2.0',len(used),'distinct batch seeds')
if __name__=='__main__':main()
