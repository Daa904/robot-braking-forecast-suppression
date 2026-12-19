"""Audit change/timeout policies on input boxes. Exact counterexample and prefix test."""
from matched import *
from collections import Counter
from itertools import product

def example():
    box=tuple(map(F,['9.02','9.20','1.30','1.36','1.10','1.20']))
    actual=tuple(map(F,['9.03','1.35','1.19']))
    mid=tuple((x+y)/2 for x,y in zip(box[::2],box[1::2]))
    def h(x,s):
        d,v,b=x
        u=F(3,10)
        return max(0,min(d/v-v/(2*b),(d-u*s-((v-u)**2+u*u)/(2*b))/(v-u)))
    p,y1,y2=map(F,('6.90','6.94','7.12'))
    assert h(mid,y1)==h(mid,y2) and h(actual,p)==h(actual,y1)
    delay=h(actual,p)-h(actual,y2)
    assert delay>F(1,50) and h(actual,y2)>F(3) and h(actual,p)<7
    print('Clipping witness',float(delay*1000),'ms',delay,'seconds, risk 0.95')
    return dict(delay_seconds=str(delay),risk='19/20',midpoint=[str(z) for z in mid])

def block(job):
    t,i=job
    vis,_=sim.generate(seed(i))
    box,p,y,f=vis
    ent=old.entries(vis)
    result=[]
    for rule,mask in [('D14',delta(vis,14,400)),('Dfit',delta(vis,t['ms'],t['timeout']))]:
        num=Counter()
        for col,(send,row) in enumerate(zip(mask.tolist(),ent)):
            assert not (send&~row[0])
            active=row[1]
            timed=row[8:14]
            for j in cert.BITS[active&~send]:
                prefix=send&((1<<j)-1)
                plan=bounded.code(j+1,prefix,active,timed)
                num['tested']+=1
                if plan is True:continue
                raw=(tuple(float(b[col]) for b in box),float(p[col]),tuple(map(float,y[:,col])),tuple(map(float,f[:,col])))
                data=cert.rational(raw,j+1)
                if plan is not False:
                    num['joint']+=1
                    if bounded.finish(data,prefix,plan,validate=True):continue
                # Confirm failure directly at a rational state. A quick failure
                # requires a strict witness against the strongest unprotected target.
                if plan is False:
                    candidates=cert.BITS[prefix&~timed[j]]
                    strongest=max([data[1]]+[data[2][u] for u in candidates])
                    reduced=(data[0],data[1],data[2],data[3])
                    assert bounded.strict(data,j,strongest)
                    if not any(cert.direct(data,prefix,x)>cert.LIMIT for x in product(*[data[0][l:l+2] for l in (0,2,4)])):
                        choices=cert.alternatives(reduced,j,prefix&~timed[j])
                        proof=next(out for condition in choices if (out:=cert.geometry(data,[condition])) is not None)
                        state=cert.witness(data,proof)
                        assert cert.direct(data,prefix,state)>cert.LIMIT
                num['fail']+=1
                num['slot'+str(j+1)]+=1
                break
        result.append(dict(batch=i,rule=rule,**{k:num[k] for k in ('tested','joint','fail','slot1','slot2','slot3','slot4','slot5','slot6')}))
    return result

if __name__=='__main__':
    example()
    src=Path(sys.argv[1])
    par=load(src/'calibration.json')['chosen']
    with ProcessPoolExecutor(int(sys.argv[3])) as pool:rows=[row for b in pool.map(block,[(par,i) for i in range(64)]) for row in b]
    putcsv(Path(sys.argv[2]),rows)
    for r in ('D14','Dfit'):print(r,{k:sum(t[k] for t in rows if t['rule']==r) for k in list(rows[0])[2:]})
