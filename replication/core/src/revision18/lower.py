"""A36 lower bound via finite branching on common numerical prefixes (integer weights)."""
from __future__ import annotations
from functools import lru_cache
from fractions import Fraction as F
from . import law
B=tuple(1<<j for j in range(6))
DAY=tuple(F(x,1000) for x in (2135,2535,2935,3335,3735,4045))
U,T,L=F(3,10),F(1,50),F(9,100)
ACTIONS={'A':((6,2,1),(1,2,3)),'B':((3,1),(1,2)),'C':((4,3,2),(1,2,2)),
         'D':((2,1,1),(1,2,2)),'E':((1,4,2,1),(1,2,2,2)),
         'F':((1,3,2,1),(1,2,2,2)),'G':((1,3,1,1),(1,2,2,2)),'H':((1,1,1,1),(1,2,2,2))}
def h(state,y):
    d,v,b=state
    return max(0,min(d/v-v/(2*b),(d-U*y-((v-U)**2+U**2)/(2*b))/(v-U)))

def physical_A():
    # Full public box. A delay-limited third transmission and a clamped first
    # brake time yield different worst states on two common-prefix paths.
    d0,d1,v0,v1,b0,b1=map(F,('6.8','9.2','1.3','1.6','.8','1.2'))
    prior=F('6.86')
    early=(d1,v0,b1)
    late=(F('7.9'),v0,b1)
    upper=F('2.967')
    y=(d1-(v0-U)*upper-((v0-U)**2+U**2)/(2*b1))/U
    head=(y,y+F(1,20),y+F(1,10))
    a=head+tuple(prior+F(k,300) for k in (30,60,90))
    b=head+tuple(prior+F(k,300) for k in (210,240,270))
    assert min(a)>prior and min(b)>prior
    assert max(a[3:]+b[3:])<y
    assert U*F(1,20)/(v0-U)<T
    assert h(early,y)==upper>DAY[2]+T
    assert h(early,head[2])>DAY[2] and upper-h(early,head[2])>T
    # If 1 fails to protect 3, h_1 > f_3+T, hence d>d* and v<v*.
    dstar=(v0-U)*(DAY[2]+T)+U*y+((v0-U)**2+U**2)/(2*b1)
    vstar=v0+(d1-dstar)/(DAY[2]+T)
    # C(v) <= vstar*Y - v0*(v0-2u)/(2*b1). If C <= d,
    # the upper clamp places the proposal within tolerance of the prior.
    limit=vstar*max(a[3:])-v0*(v0-2*U)/(2*b1)
    assert dstar==F('9.188') and limit<dstar
    # If 1 protects 3, 1 and 2 protect all omissions; otherwise only 3
    # can matter and 2 protects it. Numerical observations below only reject.
    return prior,(head[:2],a,b),(1,3,7),(late,early),dict(
           box=(d0,d1,v0,v1,b0,b1),dstar=dstar,vstar=vstar,ceiling=limit)

def physical_BH(mode):
    # A narrow but nondegenerate observable box shared by all paths.
    x=F(8),F(7,5),F(1)
    p=F(73,10)
    box=tuple(map(F,('7.82','8.18','1.34','1.46','.9','1.1')))
    levels=((390,150,30,60,90,120),(390,150,270,180,210,240),(390,150,270,360,300,330))
    depth=2 if mode=='B' else 3 if mode in 'CD' else 4
    updates=tuple(tuple(p+F(11*k,3000) for k in v) for v in levels[:depth-1])
    head=updates[-1][:depth]
    paths=(head,)+updates
    masks=(1,)+tuple(1|B[i] for i in range(1,depth))
    dl,dh,vl,vh,bl,bh=box
    for path,mask in zip(paths,masks,strict=True):
        assert h(x,max(path))>DAY[-1]+L
        assert dl-U*max(path)-((vh-U)**2+U**2)/(2*bl)>0
        for j,value in enumerate(path):
            if mask&B[j]:continue
            for k in range(depth):
                if not mask&B[k]:continue
                assert path[k]>=value
                if k>j:assert DAY[k]+L<h((dl,vh,bl),value)
    # Any competitor using the first and pivot slots has two universal
    # protectors after purchase, including earlier items via timely arrival.
    return p,paths,masks,(x,),dict(box=box,advances_ms=levels[:depth-1])

def event(actions,cut,s):
    bad=0
    for word in range(64):
        best=max([F(0)]+[actions[i] for i in range(cut) if not word&B[i]])
        got=max([F(0)]+[actions[i] for i in range(cut) if s&B[i] and not word&B[i]])
        if best>got+T:bad|=1<<word
    return bad

def lower(name,lo,hi):
    p,paths,choices,states,data=physical_A() if name=='A' else physical_BH(name)
    mult,ceil=ACTIONS[name]
    assert len(mult)==len(paths)==len(choices)
    # Each visible prefix indexes exactly one decision tree node.
    root={}
    w={}
    obs={}
    measurements={}
    for j,(path,mask,count,weight) in enumerate(zip(paths,choices,ceil,mult,strict=True)):
        assert mask.bit_count()==count
        assert len(path)==len(paths[0]) or len(path)==6
        assert w.setdefault(path,weight)==weight
        if name!='A':
            before=(mask.bit_length()-2 if mask>1 else len(path)-1)
            # The first universal guard loses and at least one other slot succeeds.
            e=sum(1<<z for z in range(64) if z&1 and (z&((2<<before)-1))!=((2<<before)-1))
            assert law.fits(e,lo)
        actions=[]
        for state in states:
            initial=h(state,p)
            assert initial<F(655,100)
            row=tuple(max(0,initial-max(t,h(state,v))) for t,v in zip(DAY,path))
            actions.append(row)
            for k in range(1,len(path)+1):
                assert law.fits(event(row,k,mask&((1<<k)-1)),lo)
        measurements[j]=actions
        for i in range(1,len(path)+1):
            prefix=path[:i]
            root.setdefault(prefix[:-1],set()).add(prefix)
            obs0=[x[:i] for x in actions]
            assert obs.setdefault(prefix,obs0)==obs0
    @lru_cache(None)
    def admitted(node,mask):
        # Relax every policy to passing just these states near the easier
        # right endpoint. This can only lower the infimum.
        return all(law.fits(event(x,len(node),mask),hi,True) for x in obs[node])
    @lru_cache(None)
    def optimum(node,s):
        total=w.get(node,0)*s.bit_count()
        for child in sorted(root.get(node,set())):
            bit=1<<len(node)
            options=[optimum(child,y) for y in (s,s|bit) if admitted(child,y)]
            assert options
            total+=min(options)
        return total
    floor=optimum((),0)
    upper=sum(k*n for k,n in zip(mult,ceil,strict=True))
    minima=[]
    for path in paths:
        opt=min(s.bit_count() for s in range(1<<len(path))
                if all(admitted(path[:i],s&((1<<i)-1)) for i in range(1,len(path)+1)))
        minima.append(opt)
    assert tuple(minima)==ceil
    return dict(mode=name,weights=mult,best=ceil,floor=floor,denominator=upper,
                ratio=str(F(floor,upper)),node_count=len(obs),calendar=DAY,prior=p,paths=paths,
                competitors=choices,states=states,advances=measurements,**data)

if __name__=='__main__':
    from .verify import BANDS
    for name,(l,r,n,units) in BANDS.items():
        info=lower(name,law.root(l),law.root(r))
        print(name,info['floor'],info['denominator'],info['ratio'],info['node_count'])
        assert F(info['ratio'])==F(n,sum(units.values()))
