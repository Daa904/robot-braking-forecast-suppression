"""Second derivation of the raw group inputs and final-slot events for A62.
Portable plain-file entry point. Only NumPy is needed beyond the standard library.
Reads the existing core/ and fresh/ sibling folders of the v1.9-all package.
"""
import argparse,csv,hashlib,itertools,json,sys,time,zlib,os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from fractions import Fraction as F
from math import prod
from functools import lru_cache
import numpy as np
HERE=Path(__file__).resolve().parent
PORTABLE=(HERE.parent/'fresh/independent.py').exists()
LOCAL=HERE.parents[1]
PKG=HERE.parent if PORTABLE else LOCAL/'论文稿件'/'CCDC2027'/'工作'/'replication-6d25490a29bf'
DATA=HERE/'data' if PORTABLE else LOCAL/'实验结果'/'区间稳健62'
sys.path.insert(0,str(PKG/'fresh'))
from independent import scene,group,sim,old,bm,cert,pick_last,scramble,points,mask64,BANK,tm
TRIALS=(('Base','Tie-C'),('Quota-S','Quota-C'),('Base','Quota-C'))
def sha(blob):return hashlib.sha256(blob).hexdigest()
def data_sha(v):
    return sha(json.dumps(v,separators=(',',':'),sort_keys=True).encode()+b'\n')
def block(j,expected=None):
    p=DATA/'blocks'/f'{j:03d}.z'
    b=p.read_bytes()
    if expected:assert sha(b)==expected
    marker,k,rows=json.loads(zlib.decompress(b))
    assert marker==sha((DATA/'manifest.json').read_bytes()) and k==j and len(rows)==128
    return rows
@lru_cache(maxsize=32)
def cylinder(g):
    assert 1<=g<=31
    return sum(1<<n for n in range(32) if (n|g)==n)
def repeat(seed,inputs,m,reference):
    vis,actual,y,allow,slots=group(inputs,m)
    assert reference[0]==sha(allow.tobytes())
    box,p,_,f=vis
    entry=old.entries((box,p,y,f))
    first=np.dot(old.BIT,allow)&np.array([r[1]&31 for r in entry],dtype=np.uint8)
    mid=tuple((a+b)/2 for a,b in zip(box[::2],box[1::2]))
    nominal=sim.first(*mid,p)
    deadline=np.maximum(f[-1]+.045,sim.first(*mid,y[-1]))+.020
    markers={'C':np.minimum(nominal,y[-1]-1.14)<=deadline,'K':nominal<=deadline}
    tickets=np.random.default_rng([seed,5317]).random((2,512))
    labels={tag:first.copy() for tag in BANK}
    costs=[]
    for j in range(2):
        a=m*j
        live=set()
        charge={}
        for k in np.flatnonzero(allow[-1,a:a+m]).tolist():
            rec=entry[a+k]
            if rec[1]&32:
                live.add(k)
                g=int(first[a+k])&rec[7]
                charge[k]=bm.tariff(cert.BAD[5][g])
            else:charge[k]=0
        quiet={tag:{k for k in charge if k not in live or z[a+k]} for tag,z in markers.items()}
        quiet['S']=scramble(charge,live,quiet['C'],tickets[j])
        charges={}
        compare={}
        cnt=set()
        for tag in BANK:
            mode,_,key=tag.partition('-')
            flags=quiet[key or 'C']
            missing=pick_last(charge,mode,flags)
            amount=sum(charge[i] for i in missing)
            charges[tag]=amount
            cnt.add(len(missing))
            assert amount<=bm.CAP
            if tag!='Base':
                cost=tuple([amount,len(missing-flags),sum(charge[i] for i in missing-flags)])
                if key=='S':assert compare[mode+'-C']==cost
                compare[tag]=cost
            labels[tag][[a+i for i in charge if i not in missing]]|=32
        assert len(cnt)==1
        assert charges['Base']==charges['Tie-C']==reference[2+j][1]
        assert charges['Quota-C']==charges['Quota-S']==reference[2+j][2]
        costs.append(charges)
    assert data_sha({tag:sha(arr.tobytes()) for tag,arr in labels.items()})==reference[1]
    # Compute every potential word directly in the reference and the prefix.
    z,cap=points(vis,actual)
    all_events=np.dot(old.BIT,allow)
    action=old.activation(z,cap,all_events)
    prev=old.activation(z,cap,first)
    delta=prev-action
    assert np.min(delta)>=0
    events=mask64(delta>.020)
    assert np.all(old.activation(z,cap,first|(all_events&32))-action<=.020)
    for j in range(2):
        span=slice(j*m,(j+1)*m)
        d=reference[2+j]
        postings={}
        for key in BANK:
            codes=labels[key][span]
            assert int(old.POP[codes].sum())==d[0]
            if key not in {'Base','Tie-C','Quota-C','Quota-S'}:continue
            hit={}
            for k in np.flatnonzero((codes&32==0)&(events[span]!=0)):
                word=int(events[j*m+k])
                h=(word&-word).bit_length()-1
                assert word==cylinder(h)
                hit[int(k)]=h
            assert sum(tm.mass(cylinder(g)) for g in hit.values())*bm.UNIT<=costs[j][key]*tm.D
            postings[key]=hit
        for (key1,key2),groups in zip(TRIALS,d[3],strict=True):
            r,s=postings[key1],postings[key2]
            left=sorted(r[i] for i in r if i not in s)
            right=sorted(s[i] for i in s if i not in r)
            shared=sorted(r[i] for i in s if i in r)
            assert [left,right,shared]==groups
    return float(np.min(np.abs(delta-.020))),int(reference[2][0])+int(reference[3][0])
def verify_block(args):
    j,expected=args
    rows=block(j,expected)
    total=[0,0,0]
    distance=1.
    for k,(seed,identity,lines) in enumerate(rows):
        assert seed==20000000339+200003*(128*j+k)
        inputs=scene(seed,'std1024')
        assert inputs[-1]==identity
        for i,m in enumerate((128,256,512)):
            margin,n=repeat(seed,inputs,m,lines[i])
            total[i]+=n
            distance=min(distance,margin)
    return total,distance
def replay(jobs,full):
    manifest=json.loads((DATA/'manifest.json').read_bytes())
    assert manifest['jobs']==32768 and manifest['length']==128
    table=json.loads((DATA/'hashes.json').read_bytes())
    assert len(table)==256
    which=range(256) if full else (0,127,255)
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        ret=[]
        for i,v in enumerate(pool.map(verify_block,[(j,table[j]) for j in which])):
            ret.append(v)
            if (i+1)%32==0 or i==0:print('cross-checked',128*(i+1),'batches, seconds',round(time.monotonic()-start,2),flush=True)
    tuples=[sum(item[0][k] for item in ret) for k in range(3)]
    if full:
        with (DATA/'counts.csv').open(encoding='utf8') as f:
            assert tuples==[int(r['forecasts']) for r in csv.DictReader(f)]
    print('PASS independent calculation for',128*len(ret),'seeds and 7 policies, forecast totals',tuples,'minimum distance to 20 ms in s',min(item[1] for item in ret))
if __name__=='__main__':
    if not __debug__:raise ValueError('Use assertions')
    cli=argparse.ArgumentParser()
    cli.add_argument('--jobs',type=int,default=4)
    cli.add_argument('--all',action='store_true')
    cli.add_argument('--pilot',action='store_true')
    args=cli.parse_args()
    if args.pilot:
        verify_block((0,None))
        print('PASS first completed seed block against independent computation')
    else:replay(args.jobs,args.all)
