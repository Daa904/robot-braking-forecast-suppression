"""A59, exact outward intervals for bounded paired means from stored scores."""
from pathlib import Path
from fractions import Fraction as F
from math import prod,exp,log,fsum,floor
import json,csv,io,argparse
from hashlib import sha256
HERE=Path(__file__).resolve().parent
ROOT=HERE if (HERE/'manifest.json').exists() else HERE.parents[1]/'实验结果'/'非渐近确认59'
N=1024
GAMMA=F(1,720)
S=100000
DIGEST='ad015e756ff7913fbc869320dc5fd08ed48dc43224886f788d68ec1d162e0aab'
def enc(rows):
    io1=io.StringIO()
    w=csv.DictWriter(io1,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return io1.getvalue().encode()
def digest(f):return sha256(f.read_bytes()).hexdigest()
def exact_root_down(values):
    assert len(values)==N and min(values)>=0
    if min(values)==0:return 0
    # All scores are evaluated as the exact dyadic numbers represented in the output.
    full=prod(v.numerator for v in values)
    scaled=full*pow(S,N)
    denominator=720*prod(v.denominator for v in values)
    rough=exp((log(float(GAMMA))+fsum(log(float(x)) for x in values))/N)
    unit=floor(rough*S)
    while pow(unit,N)*denominator>scaled:unit-=1
    while pow(unit+1,N)*denominator<=scaled:unit+=1
    assert unit**N*denominator<=scaled<(unit+1)**N*denominator
    assert abs(unit/S-rough)<1.00001/S
    return unit
def bound(ds):
    assert len(ds)==N and all(-3<=x<=3 for x in ds)
    l=exact_root_down([3+x for x in ds])-3*S
    u=3*S-exact_root_down([3-x for x in ds])
    mean=sum(ds,F(0))/N
    assert F(l,S)<=mean<=F(u,S)
    return f'{float(mean):.10f}',f'{l/S:.5f}',f'{u/S:.5f}'

def load():
    fp=ROOT/'manifest.json'
    assert digest(fp)==DIGEST
    cfg=json.loads(fp.read_bytes())['lock']
    hh=json.loads((ROOT/'hashes.json').read_bytes())
    assert len(hh)==len(set(hh))==N and len(cfg['seeds'])==N
    out={256:[],512:[],1024:[]}
    for j,h in enumerate(hh):
        f=ROOT/f'batches/{j:04d}.json'
        assert h==digest(f)
        row=json.loads(f.read_bytes())
        assert row['protocol']==DIGEST and row['batch']==j and row['seed']==17300000533+200003*j==cfg['seeds'][j]
        for c in out:
            condition=row['tests'][f'std{c}']
            assert len(condition['rows'])==2
            for i,r in enumerate(condition['rows']):
                v=r['Last']
                assert len(set(a[0] for a in v.values()))==1
                assert v['Base'][1]==v['Tie-C'][1] and v['Quota-C'][1]==v['Quota-S'][1]
                assert v['Quota-C'][1]>=v['Base'][1]
                tags=dict(zip(cfg['cols'],condition['own_proxy'][7*i:7*i+7],strict=True))
                assert tags['Quota-C']==tags['Quota-S'] and tags['Tie-C']==tags['Tie-S']
                assert all(0<=p<=.03 for m in v.values() for p in m[3:5])
                assert max(a[1] for a in v.values())*100<=cfg['unit']*3
                out[c].append((v,condition['used']))
    return cfg,out
def reports():
    config,raw=load()
    absolute=[]
    intervals=[]
    batches=[]
    for c,sets in raw.items():
        assert len(sets)==2*N
        unit=config['unit']
        for tag in ('Base','Tie-C','Quota-S','Quota-C'):
            vals=[v[tag] for v,_ in sets]
            assert all(used==sets[0][1] for v,used in sets)
            absolute.append(dict(robots=c,rule=tag,groups=len(sets),
                forecasts=sum(x[0] for x in vals),mean_forecasts=sum(x[0] for x in vals)/len(vals),
                bytes_group=sets[0][1],fee_pp=sum(x[1] for x in vals)*100/(unit*len(vals)),
                peak_pp=max(x[1] for x in vals)*100/unit,
                ind_pp=fsum(x[3] for x in vals)*100/len(vals),common_pp=fsum(x[4] for x in vals)*100/len(vals)))
        for first,second in config['pairs']:
            for k,law in enumerate(['ind','common'],3):
                dif=[100*(F(row[first][k])-F(row[second][k])) for row,_ in sets]
                fees=[row[second][1]-row[first][1] for row,_ in sets]
                assert min(fees)>=0
                if first!='Base' or second!='Quota-C':assert max(fees)==0
                means=[(x+y)/2 for x,y in zip(dif[::2],dif[1::2],strict=True)]
                a,l,u=bound(means)
                key=dict(robots=c,first=first,second=second,law=law)
                intervals.append(dict(**key,mean_pp=a,low=l,high=u,improved=sum(x>0 for x in dif),
                        same=sum(x==0 for x in dif),worse=sum(x<0 for x in dif),more_fee=sum(x>0 for x in fees),
                        max_change_pp=float(max(dif)),min_change_pp=float(min(dif))))
                for j,z in enumerate(means):
                    batches.append(dict(**key,batch=j,batch_pp=str(z)))
    assert len(intervals)==18 and len(batches)==18432
    return {'absolute.csv':enc(absolute),'intervals.csv':enc(intervals),'means.csv':enc(batches)}
def main(create):
    assert __debug__
    out=reports()
    for n,b in out.items():
        f=ROOT/n
        if create:
            with f.open('xb') as fp:fp.write(b)
        assert f.read_bytes()==b
    print('PASS 1024 paired batches, 6144 groups, 43008 policy-group records, 18 simultaneous bounds')
    for r in csv.DictReader(io.StringIO(out['intervals.csv'].decode())):
        print(*(r[k] for k in ('robots','first','second','law','mean_pp','low','high','improved','worse','more_fee')))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--create',action='store_true')
    main(parser.parse_args().create)
