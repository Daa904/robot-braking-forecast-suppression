"""Tie the two actuator worlds to the paper examples, numerical witnesses and recorded link 5."""
from common import *
from fractions import Fraction as F
def scenes(witnesses):
    items=[]
    for tag,advance in [('down', [330,150,30,60,90,120]),('up',[330,150,300,180,210,240])]:
        h0=sim.first(8.,1.4,1.,7.3)
        targets=7.3+np.array(advance)*11/3000
        assert np.allclose(h0-sim.first(8.,1.4,1.,targets),np.array(advance)/1000)
        # Recompute the point-state policy at the design point over every word.
        def good(n,mask):
            def best(w,s):return max([0]+[advance[j] for j in range(n) if s>>j&1 and not w>>j&1])
            return sum(v for w,v in enumerate(cert.MASS) if best(w,63)>best(w,mask)+20)<=cert.LIMIT
        counts=[]
        for choice in (0,2,3):
            mask=0
            for j in range(6):
                if (j+1==choice and mask.bit_count()==1 and (choice==2 or advance[1]<=advance[2]+20)) or not good(j+1,mask):mask|=1<<j
                assert good(j+1,mask)
            if choice==0:assert mask==57
            counts.append(mask.bit_count())
        assert counts==([4,2,4] if tag=='down' else [4,5,2])
        opt=min(mask.bit_count() for mask in range(64) if all(good(n,mask) for n in range(1,7)))
        assert opt==2 and 2*counts[1]+3*counts[2]+2*counts[0]==24
        items.append(dict(case=tag,A=h0-max(advance[1:])/1000,H=h0-max(advance[3:])/1000,
            clear=6.,v=.2,b=1/7,u=.3/7))
    rows=[r for r in rep.read('webots33/pairs.csv') if r['mask']=='1' and r['link']=='5']
    a,h=[next(float(r['brake_s']) for r in rows if r['policy']==k) for k in ['A','H']]
    assert abs(h-a-.021)<1e-12
    items.append(dict(case='gap21',A=a,H=h,clear=6.9,v=.20,b=.24,u=.06))
    for k in ('peak','switch'):
        w=witnesses[k]
        items.append(dict(case=k,A=w['t_A'],H=w['t_H'],clear=w['clear'],v=w['v']/7,b=w['b']/7,u=.3/7))
    return items

def check():
    items=scenes(load(HERE/'results'/'tables'/'witnesses.json'))
    assert items==load(HERE/'actuator'/'scenes.json')
    assert [items[2]]*5==load(HERE/'phase'/'scenes.json')
    rows=[r for r in rep.read('webots33/pairs.csv') if r['link']=='5' and r['policy']=='H']
    assert sorted(int(r['mask']) for r in rows)==list(range(64))
    risk=[F(0)]*3
    for r in rows:
        weight=F(int(cert.MASS[int(r['mask'])]),int(cert.DEN))
        d=F(r['exact_ms'])
        assert abs(float(d)-float(r['delta_ms']))<1e-8
        risk[0]+=weight*(d>20)
        risk[1]+=weight*(int(r['first_drop_shift_ms'])>20)
        risk[2]+=weight*min(1,max(0,(d-20)/20))
    assert [round(float(q*1000),3) for q in risk]==[25.344,.940,2.160]
    print('PASS Fig. 1 optima, actuator inputs, link 5 risk per thousand',*[float(q*1000) for q in risk])

if __name__=='__main__':check()
