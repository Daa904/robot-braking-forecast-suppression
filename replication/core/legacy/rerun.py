"""Optional numerical replication using the published seeds. NumPy only."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
import numpy as np
import scene
import trigger as rules
from verify import DATA,read,near,checksum,SEEDS,N,NB,one,branches,label,word_rows
from demo import law

LAWS=tuple(product((2,5),(70,75,80,90,95)))+((5,50),(8,70))
W=np.array([law(F(p,100),F(a,100))[0] for p,a in LAWS],dtype=np.int64)
UNITS=[law(F(p,100),F(a,100))[1] for p,a in LAWS]
ARMS='GCJFE'
cfg=json.loads((DATA/'policies.json').read_bytes())


def extra_masks(study,vis,masks):
    levels=rules.score(vis,masks)
    extra={}
    for name,item in cfg.items():
        if study==33 and name not in ('Oref','Flean','Elean'):continue
        for k in ['lo','hi']:
            spec=item[k]
            i=ARMS.index(spec['base'])
            extra[label(spec)]=rules.extra(masks[i],levels[:,i],spec['fee'],spec['slots']=='6')
    if study==33:
        for name in ['E8','F8']:
            i=ARMS.index(name[0])
            assert rules.UNIT%125==0
            extra[name]=rules.extra(masks[i],levels[:,i],rules.UNIT//125-1,True)
    return extra


def check_causality():
    vis,latent=scene.generate(11290000079,256)
    box,p,y,f=vis
    masks,_=rules.select(vis,rules.entries(vis))
    scores=rules.score(vis,masks)
    for depth in range(1,6):
        second=y.copy()
        second[depth:]=np.where(y[depth:]>p,p-1,p+2)
        other=box,p,second,f
        new,_=rules.select(other,rules.entries(other))
        assert not ((new^masks)&((1<<depth)-1)).any()
        if depth==5:
            assert np.array_equal(scores[0],rules.score(other,new)[0])
    print('PASS five unseen suffix substitutions for 256 inputs')


def simulate(study,ids):
    if study==30:
        saved=json.loads((DATA/'30-independent.json').read_bytes())
    elif study==32:
        saved={(int(r['batch']),r['method']):(float(r['cost']),float(r['risk'])) for r in read('32-paired.csv')}
    else:
        saved=word_rows()
    frequencies=Counter()
    totals=Counter()
    peaks=Counter()
    for idx in ids:
        root=SEEDS[study]+200003*idx
        vis,(x,t,clearance)=scene.generate(root,N)
        ent=rules.entries(vis)
        masks,diagnostics=rules.select(vis,ent)
        selected=dict(zip(ARMS,masks,strict=True))
        if study!=30:selected.update(extra_masks(study,vis,masks))
        # Latent data are accessed for the first time after completing all decisions.
        box,p,y,f=vis
        z=np.maximum(t,scene.first(*x,y))
        c=np.minimum(clearance,scene.first(*x,p))
        ref=rules.activation(z,c,np.array([row[0] for row in ent],dtype=np.uint8))
        if study==30:
            check=saved[idx]
            assert check['seed']==root and check['fallbacks']==diagnostics['online_undecided']
            counts=[rules.minimum(vis,i,e,masks[:,i]) for i,e in enumerate(ent)]
            assert None not in counts and sum(counts)==check['minimum']==check['maximum']
            frequencies.update((int(s).bit_count(),m) for s,m in zip(masks[4],counts,strict=True))
        temp={}
        for lab,mask in selected.items():
            delta=rules.activation(z,c,mask)-ref
            assert delta.min()>=0
            bad=delta>rules.THRESHOLD
            freq=bad.sum(axis=1).tolist()
            sent=int(rules.POP[mask].sum())
            if study==30:
                total=[sum(v*int(u) for v,u in zip(freq,row,strict=True)) for row in W]
                assert [sent,*total,float(delta.max())]==check['outcomes'][lab],(study,idx,lab)
                temp[lab]=sent,total[5]
                for j,row in enumerate(W):
                    mass=row@bad
                    peaks[lab,j]=max(peaks[lab,j],int(mass.max()))
                    totals[lab,j]+=int(np.sum(mass>(3*UNITS[j]//100)))
            elif study==32:
                temp[lab]=sent,sum(v*int(u) for v,u in zip(freq,rules.WT,strict=True))
            else:
                assert [sent,*freq]==saved[idx,lab],(study,idx,lab)
        if study==32:
            for name in [*ARMS,*cfg]:
                parts,den=branches(cfg,name)
                out=[1000*sum(weight*temp[key][j] for key,weight in parts)/(den*N*scale)
                     for j,scale in enumerate([1,rules.DEN])]
                for v,u in zip(out,saved[idx,name],strict=True):near(v,u)
        if (idx+1)%16==0 or len(ids)<4:print('PASS',study,'batch',idx,flush=True)
    if len(ids)==NB[study] and study==30:
        actual=read('31-frequencies.csv')
        expected={(int(r['number']),int(r['minimum'])):int(r['n']) for r in actual if r['depth']=='6'}
        assert dict(frequencies)==expected
        for r in read('30-results.csv'):
            j=LAWS.index((round(float(r['p'])*100),round(float(r['alpha'])*100)))
            near(r['peak'],peaks[r['method'],j]/UNITS[j])
            assert int(r['over'])==totals[r['method'],j]
    print('PASS study',study,N*len(ids),'re-generated approaches',flush=True)


def bootstrap():
    """Independent check of the validation-sample mean-matching interval."""
    vals={(int(x['batch']),x['method']):[float(x['cost']),float(x['risk'])] for x in read('32-paired.csv')}
    rng=np.random.default_rng(11700000103)
    saved={key:[] for key in 'OFE'}
    paired={key:np.array([vals[i,key+'low']+vals[i,key+'high'] for i in range(64)]) for key in saved}
    for _ in range(50):
        picks=rng.integers(0,64,size=(1000,64))
        for key,cells in paired.items():
            a,lo,b,hi=cells[picks].mean(1).T
            w=(1-lo)/(hi-lo)
            assert np.all((w>=0)&(w<=1))
            saved[key].extend(a+(b-a)*w)
    for r in read('32-matched-diff.csv'):
        left,right=r['comparison'].split('-')
        vals=np.subtract(saved[left],saved[right])
        lo,hi=np.quantile(vals,[.025/3,1-.025/3])
        near(lo,r['lo'])
        near(hi,r['hi'])
    print('PASS 50000 paired bootstrap resamples, 3 matched contrasts')


if __name__=='__main__':
    parser=ArgumentParser()
    kind=parser.add_mutually_exclusive_group()
    kind.add_argument('--all',action='store_true')
    kind.add_argument('--quick',action='store_true')
    parser.add_argument('--study',type=int,choices=[30,32,33])
    opts=parser.parse_args()
    checksum()
    check_causality()
    bootstrap()
    for key in [opts.study] if opts.study else (30,32,33):
        simulate(key,range(NB[key]) if opts.all else [0,NB[key]-1])
    print('PASS numerical replication',np.__version__)
