"""Offline replication of intervals, frequencies and exact signs. Standard library only."""
from csv import DictReader
from fractions import Fraction as F
from hashlib import sha256
from functools import lru_cache
from pathlib import Path
from math import sin,cos,pi,tan,sqrt,isclose,fsum
from statistics import mean,stdev
import json
import demo
import certificate
import word_algebra as wa

HERE=Path(__file__).resolve().parent
DATA=HERE/'data'
SEEDS={30:11300000081,32:11600000101,33:11800000117}
N=8192
NB={30:64,32:64,33:128}


def checksum():
    assert __debug__, 'Run without -O'
    files=json.loads((HERE/'checksums.json').read_text(encoding='utf8'))
    for path,digest in files.items():
        assert sha256((HERE/path).read_bytes()).hexdigest()==digest,path
    print('PASS',len(files),'local hashes')


def read(file):
    with (DATA/file).open(encoding='utf-8-sig',newline='') as f:
        return list(DictReader(f))


def one(rows,**key):
    tab=[row for row in rows if all(row[k]==str(v) for k,v in key.items())]
    assert len(tab)==1,key
    return tab[0]


def near(x,y):
    assert isclose(float(x),float(y),abs_tol=2e-10,rel_tol=1e-11),(x,y)


@lru_cache(None)
def critical(n,tests):
    # Integrate the Student density by substituting t=sqrt(df)*tan(theta).
    df=n-1
    assert df%2==1
    def area(z):
        a=z
        for j in range(2,df,2):
            a=((j-1)*a+sin(z)*cos(z)**(j-1))/j
        return a
    level=(1-.05/tests)*area(pi/2)
    lo,hi=0,pi/2
    for _ in range(65):
        mid=(hi+lo)/2
        if area(mid)<level: lo=mid
        else: hi=mid
    return sqrt(df)*tan((lo+hi)/2)


def paired(values,tests,comparison,cols):
    avg=mean(values)
    half=stdev(values)*critical(len(values),tests)/sqrt(len(values))
    for k,z in zip(cols,(avg,avg-half,avg+half),strict=True):
        near(comparison[k],z)
    return avg


def fixed():
    rows=read('30-paired.csv')
    tab=read('30-results.csv')
    for r in rows:
        assert int(r['root'])==SEEDS[30]+int(r['batch'])*200003
    for r in read('30-contrasts.csv'):
        vals=[float(one(rows,comparison=r['comparison'],metric=r['metric'],batch=i)['value']) for i in range(64)]
        delta=paired(vals,6,r,('per1000','lo','hi'))
        x,y=[one(tab,p=.05,alpha=.7,method=k) for k in r['comparison'].split('-')]
        diff=1000*(int(x['sent'])-int(y['sent']))/(N*64) if r['metric']=='sent' else float(x['per1000'])-float(y['per1000'])
        near(delta,diff)
    cases=[r for r in read('31-frequencies.csv') if r['depth']=='6']
    assert sum(int(r['n']) for r in cases)==N*64
    assert sum(int(r['n'])*int(r['minimum']) for r in cases)==483346
    assert sum(int(r['n'])*int(r['number']) for r in cases)==483803
    assert sum(int(r['n']) for r in cases if r['ratio']=='1')==181914
    assert sum(int(r['n']) for r in cases if int(r['minimum']))==182366
    assert int(one(cases,ratio='2')['n'])==5
    print('PASS fixed-cap contrasts, 181914/182366 minima and five doubled counts')


def matched():
    rows=read('32-paired.csv')
    vals={(int(r['batch']),r['method']):(float(r['cost']),float(r['risk'])) for r in rows}
    assert len(vals)==len(rows)
    for r in rows:
        assert int(r['root'])==SEEDS[32]+int(r['batch'])*200003
    for r in read('32-diffs.csv'):
        a,b=r['comparison'].split('-')
        j=['cost','risk'].index(r['value'])
        paired([vals[i,a][j]-vals[i,b][j] for i in range(64)],4,r,('diff','lo','hi'))
    matched_cost={}
    for r in read('32-matched.csv'):
        lab=r['menu']
        low,high=(tuple(mean(vals[i,lab+t][k] for i in range(64)) for k in (0,1)) for t in ['low','high'])
        w=(1-low[1])/(high[1]-low[1])
        assert 0<=w<=1
        near(w,r['hi_weight'])
        matched_cost[lab]=low[0]+w*(high[0]-low[0])
        near(r['cost'],matched_cost[lab])
    for r in read('32-matched-diff.csv'):
        a,b=r['comparison'].split('-')
        near(matched_cost[a]-matched_cost[b],r['diff'])
    print('PASS frozen paired contrasts and test-mean interpolation, E minus O',matched_cost['E']-matched_cost['O'])


def label(spec):
    return spec['base']+spec['slots']+'_'+str(spec['fee'])


def branches(cfg,lab):
    if lab not in cfg:return [(lab,1)],1
    obj=cfg[lab]
    w=F(obj['high_weight'])
    return [(label(obj['lo']),w.denominator-w.numerator),(label(obj['hi']),w.numerator)],w.denominator


def word_rows():
    rows=read('33-words.csv')
    assert len(rows)==13*128
    data={}
    for r in rows:
        key=int(r['batch']),r['tag']
        assert key not in data and int(r['seed'])==SEEDS[33]+key[0]*200003
        arr=[int(r['sent'])]+[int(r['w'+str(j)]) for j in range(64)]
        assert arr[1]==arr[64]==0 and all(0<=k<=N for k in arr[1:])
        data[key]=arr
    return data


def uniform():
    cfg=json.loads((DATA/'policies.json').read_bytes())
    raw=word_rows()
    def mix(i,lab):
        parts,den=branches(cfg,lab)
        return [sum(raw[i,key][col]*weight for key,weight in parts) for col in range(65)],den
    obj=json.loads((DATA/'33-exact.json').read_bytes())
    table=read('33-intervals.csv')
    assert len(table)==86
    for lab in ['F8','E8','Flean','Elean']:
        batches=[]
        words=[0]*64
        for i in range(128):
            x,k=mix(i,lab)
            y,m=mix(i,'Oref')
            denom=N*k*m
            cost,*row=[a*m-b*k for a,b in zip(x,y,strict=True)]
            words=[a+b for a,b in zip(words,row,strict=True)]
            coeff=wa.normalized(row,denom)
            batches.append([1000*float(F(cost,denom))]+[1000*float(z) for z in coeff])
        cert=obj[lab]
        assert words==cert['word_difference'] and 128*denom==cert['denominator']
        exact=wa.normalized(words,128*denom)
        assert [str(z) for z in exact]==cert['coefficients']
        if lab in ('F8','E8'):
            assert max(exact)<0
            for pair,val in zip([(-1,-1),*wa.POS],zip(*batches),strict=True):
                row=one(table,method=lab,i=pair[0],j=pair[1])
                paired(val,86,row,('per1000','low','high'))
                assert (float(row['high'])<0)==(pair!=(-1,-1) or lab=='E8')
    points=read('33-points.csv')
    assert len(points)==120
    cache={}
    for row in points:
        lab=row['method']
        if lab not in cache:
            parts,den=branches(cfg,lab)
            cache[lab]=([sum(raw[b,k][j]*w for b in range(128) for k,w in parts) for j in range(65)],128*N*den)
        (cnt,*counts),n=cache[lab]
        masses,d=demo.law(F(row['p']),F(row['alpha']))
        near(row['cost'],1000*cnt/n)
        near(row['risk'],1000*sum(a*b for a,b in zip(counts,masses,strict=True))/(d*n))
    print('PASS 120 expected means, 4 exact coefficient surfaces and 86 simultaneous intervals')


def sizes():
    rows=read('21-sizes.csv')
    for size,through,last in [(128,3167,225),(256,6476,220),(512,12486,209),(1024,22587,202)]:
        r=one(rows,cars=size,gap_s=2.2,method='G2time')
        assert int(r['chains'])==65536
        near(through,float(r['peak100'])*65536)
        near(last,float(r['end100'])*65536)
    fleet=read('20-fleets.csv')
    for law,x,y in [('iid',2.096,.609),('burst',14.645,.490)]:
        for k,expected in [('Shadow',x),('Pool',y)]:
            r=one(fleet,law=law,cars=1024,kbit_s=256,method=k)
            assert int(r['slots_round'])==119 and round(100*float(r['mean_indep']),3)==expected
    print('PASS exit-shift denominators and same-capacity group risks')


if __name__=='__main__':
    checksum()
    demo.sharp()
    demo.rectangle()
    g=certificate.test()
    assert not g['first_unresolved'] and g['events']==3246 and g['steps']==22722
    assert wa.test()==2688
    print('PASS nested-event and word-probability certificates')
    fixed()
    matched()
    uniform()
    sizes()
    print('PASS offline data and proof checks. Use rerun.py for new numerical executions.')
