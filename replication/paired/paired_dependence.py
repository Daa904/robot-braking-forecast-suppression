"""A61, a paired Fréchet calculation under arbitrary conditional dependence.

Reads an extracted, unmodified v1.9-all package. Option --package selects its
directory. Only --create writes results. Reusing A59 is explicit here.
"""
import sys, csv, json, io, argparse, itertools, hashlib, math, os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from unittest.mock import patch
HERE=Path(__file__).resolve().parent
A=HERE.parents[1]
LOCAL=A/'实验结果'/'配对依赖61'
SCHEDULES=(('Base','Tie-C'),('Quota-S','Quota-C'),('Base','Quota-C'))
SPEC='26d74d0d60bae4ad50c325e6d100b7694dd6e921fec6b851775942e4eac65b88'
TARGET='6d25490a29bf9341b66f54e0a7beabbffb54eb81afc14aec1fc04159d0275a86'
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def check_package(base):
    sha=json.loads((base/'SHA256.json').read_bytes())
    assert len(sha)==1308
    for p,h in sha.items():
        assert (base/p).resolve().is_relative_to(base) and digest(base/p)==h,p
def prepare(base):
    global R
    sys.path.insert(0,str(base/'fresh'))
    import independent as R
    assert R.ROOT==base/'fresh'
    assert R.tm.D==sum(R.cert.MASS)

def bound(x,y,c):
    return max(0,max(x,default=0)-sum(c))-sum(y),sum(x)-max(0,max(y,default=0)-sum(c))

def witness(x,y,c,D):
    # Build the lower endpoint by one uniform variable with integer atom lengths.
    # Each event has exactly its own marginal. Construct X as nested intervals.
    total=sum(c)
    assert sum(x)+total<=D and sum(y)+total<=D
    def stacked(seq,offset):
        return list(itertools.pairwise(itertools.accumulate(seq,initial=offset)))
    ax=[(0,v) for v in x]
    by=stacked(y,total)
    common=stacked(c,0)
    intervals=ax+by+common
    assert [b-a for a,b in intervals]==x+y+c and all(0<=a<=b<=D for a,b in intervals)
    def union(arr):
        j=s=0
        for a,b in sorted(arr):
            s+=max(b-max(j,a),0)
            j=max(b,j)
        return s
    return union(ax+common)-union(by+common)
def grid():
    # All subsets of five uniform atoms; group by individual margins only.
    # Up to two X, two Y and two C events, each with 0..2 atoms.
    D=5
    mask=[i for i in range(1<<D) if i.bit_count()<=2]
    families={}
    for a,b in itertools.product(mask,repeat=2):
        families.setdefault((a.bit_count(),b.bit_count()),set()).add(a|b)
    checks=examined=0
    for (x,X),(y,Y),(c,C) in itertools.product(families.items(),repeat=3):
        if max(sum(x),sum(y))+sum(c)>D:continue
        scores=[(i|k).bit_count()-(j|k).bit_count() for i,j,k in itertools.product(X,Y,C)]
        assert bound(x,y,c)==(min(scores),max(scores))
        checks+=1
        examined+=len(scores)
    assert checks>300
    return checks,examined

def components(maps,first,second):
    a,b=maps[first],maps[second]
    assert all(a[i]==b[i] for i in a.keys()&b.keys())
    return [[g[k] for k in sorted(keys)] for g,keys in [(a,a.keys()-b.keys()),(b,b.keys()-a.keys()),(a,a.keys()&b.keys())]]

def run(i):
    # Observe masks computed by the packaged replay. No change to decisions or scores.
    capture=[]
    original=R.tm.deterministic
    def record(words):
        capture.append(({k:int(w) for k,w in enumerate(words) if w},len(words)))
        return original(words)
    with patch.object(R.tm,'deterministic',record):
        totals=R.run(i)
    assert len(capture)==len(R.STD)*2*len(R.BANK)
    rows=[]
    for n,label in enumerate(R.STD):
        m=int(label[3:])//2
        for idx in range(2):
            offset=2*len(R.BANK)*n+idx
            maps={}
            for j,tag in enumerate(R.BANK):
                vals,length=capture[offset+2*j]
                assert length==m and all(w&(1<<31) and w>>32==0 for w in vals.values())
                maps[tag]=vals
            for first,second in SCHEDULES:
                events=components(maps,first,second)
                X,Y,C=[[int(R.tm.mass(v)) for v in a] for a in events]
                D=int(R.tm.D)
                assert 100*(sum(C)+max(sum(X),sum(Y)))<=3*D
                lo,hi=bound(X,Y,C)
                assert lo==witness(X,Y,C,D) and hi==-witness(Y,X,C,D)
                left,right=[original(maps[f].values()) for f in (first,second)]
                ind=left[1]-right[1]
                common=left[2]-right[2]
                assert Q(lo,D)<=min(ind,common)<=max(ind,common)<=Q(hi,D)
                # Keep the full lists of elementary local word events for an independent check.
                marks=['.'.join(format(w,'x') for w in line) for line in events]
                rows.append([2*m,i,idx,first,second,*marks,lo,hi,float(100*ind),float(100*common)])
    return rows,totals

def make_csv(rows):
    h=io.StringIO()
    csv.writer(h,lineterminator='\n').writerows(rows)
    return h.getvalue().encode()

def analyze(base,N,jobs):
    checks,combos=grid()
    print('PASS discrete marginal test',checks,combos,flush=True)
    all_rows=[]
    budgets=[0,0,0]
    if jobs==1:
        iterator=map(run,range(N))
    else:
        pool=ProcessPoolExecutor(max_workers=jobs,initializer=prepare,initargs=(base,))
        iterator=pool.map(run,range(N),chunksize=8)
    for i,(rows,totals) in enumerate(iterator):
        all_rows.extend(rows)
        budgets=[x+y for x,y in zip(budgets,totals,strict=True)]
        if (i+1)%256==0:print('verified',i+1,flush=True)
    if jobs!=1:pool.shutdown()
    D=int(R.tm.D)
    with (base/'fresh/intervals.csv').open(encoding='utf8') as f:
        fixed={(int(r['robots']),r['first'],r['second'],r['law']):r for r in csv.DictReader(f)}
    stats=[['robots','first','second','groups','lower_pp','ind_pp','common_pp','upper_pp','lower_num','upper_num','denominator','always_better','always_identical','always_worse','both_directions','nonnegative','nonpositive']]
    for m,(a,b) in itertools.product((256,512,1024),SCHEDULES):
        rows=[r for r in all_rows if r[0]==m and r[3:5]==[a,b]]
        L,U,I,C=[list(t) for t in zip(*(r[8:] for r in rows),strict=True)]
        assert len(rows)==2*N
        sI=math.fsum(I)/(2*N)
        sC=math.fsum(C)/(2*N)
        if N==1024:
            for k,x in [('ind',sI),('common',sC)]:
                assert abs(x-float(fixed[m,a,b,k]['mean_pp']))<5.1e-11
        den=D*2*N
        row=[m,a,b,2*N,100*sum(L)/den,sI,sC,100*sum(U)/den,sum(L),sum(U),den,
             sum(l>0 for l in L),sum(l==u==0 for l,u in zip(L,U)),sum(u<0 for u in U),
             sum(l<0<u for l,u in zip(L,U)),sum(l>=0 for l in L),sum(u<=0 for u in U)]
        stats.append(row)
        print(*row[:8],*row[11:],flush=True)
    assert len(all_rows)==18*N
    if N==1024:assert budgets==[290739,587383,997749]
    return {'groups.csv':make_csv([['robots','batch','group','first','second','X','Y','C','lower','upper','ind_pp','common_pp'],*all_rows]),
            'summary.csv':make_csv(stats),
            'certificate.json':(json.dumps(dict(denominator=D,protocol=SPEC,program=digest(Path(__file__)),input_zip=TARGET,
                tests=checks,grid_combinations=combos,paired_rows=len(all_rows),forecasts=budgets),indent=2)+'\n').encode()}
if __name__=='__main__':
    if not __debug__:raise ValueError('Use assertions')
    cli=argparse.ArgumentParser()
    cli.add_argument('--package',type=Path)
    cli.add_argument('--dest',type=Path)
    cli.add_argument('--jobs',type=int,default=3)
    cli.add_argument('--create',action='store_true')
    cli.add_argument('--smoke',action='store_true')
    args=cli.parse_args()
    base=args.package or A/'论文稿件'/'CCDC2027'/'工作'/('replication-'+TARGET[:12])
    root=args.dest or LOCAL
    assert digest(root/'方案.md')==SPEC
    if not args.package:assert digest(A/'论文稿件'/'replication-v1.9-all.zip')==TARGET
    check_package(base.resolve())
    prepare(base.resolve())
    files=analyze(base.resolve(),3 if args.smoke else 1024,args.jobs)
    if not args.smoke:
        for name,data in files.items():
            f=root/name
            if args.create:
                with f.open('xb') as fp:fp.write(data)
            assert f.read_bytes()==data
        print('PASS paired conditional bounds, bytes',sum(map(len,files.values())))
