"""A40. Exact moments for uniform tag permutations, silent padding and fixed strata."""
from __future__ import annotations
from fractions import Fraction as F
from itertools import permutations
from math import comb

def costs(x,y,z,h):
    assert 0<=h<=3
    return (x,x)+(y,)*h+(z,)*(5-h)

def moments(rows):
    # Return fixed-input mean, independent variance and balanced variance.
    n=len(rows)
    if n==0:return F(0),F(0),F(0)
    padded=7*((n+6)//7)
    totals=[0]*7
    norm=mu=0
    for r in rows:
        assert len(r)==7
        u=sum(r)
        mu+=u
        for k,v in enumerate(r):
            g=7*int(v)-u
            totals[k]+=g
            norm+=g*g
    same=sum(s*s for s in totals)
    assert sum(totals)==0 and 0<=same<=n*norm
    return F(mu,7),F(norm,343),F(padded*norm-same,343*(padded-1))

def partition(rows,keys):
    mu,ind,allvar=moments(rows)
    strata={}
    for x,k in zip(rows,keys,strict=True):
        strata.setdefault(k,[]).append(x)
    comps=list(zip(*(moments(v) for v in strata.values())))
    assert sum(comps[0])==mu and sum(comps[1])==ind
    return mu,ind,allvar,sum(comps[2])

def direct(rows):
    # Cross-check by summing over distinct index assignments for pairs.
    m=7*((len(rows)+6)//7)
    r=m//7
    total=F(0)
    for i,x in enumerate(rows):
        total+=F(sum(u*u for u in x),7)
        for y in rows[:i]:
            cross=sum(a*b*r*(r-(j==k)) for j,a in enumerate(x) for k,b in enumerate(y))
            total+=F(2*cross,m*(m-1))
    return total-F(sum(map(sum,rows)),7)**2

def audit():
    d,u,t=costs(2,4,4,3),costs(5,2,4,3),costs(2,2,1,3)
    rows=[d,u,t,costs(6,0,1,2),costs(0,1,1,0),costs(1,1,1,3),costs(2,4,3,2)]
    for n in range(1,8):
        group=rows[:n]
        mu,iw,bw=moments(group)
        brute=[sum(s[k] for s,k in zip(group,p)) for p in permutations(range(7),n)]
        assert F(sum(brute),len(brute))==mu
        assert F(sum(z*z for z in brute),len(brute))-mu**2==bw==direct(group)
    for g in (rows+[u],rows+[d,u,t],17*rows+[u]):
        assert moments(g)[2]==direct(g)
    mean,iid,mix=moments([d,u])
    assert mix>iid
    examples={}
    n=119
    for tag,r,minimum in [('down',d,2),('up',u,2),('up3',t,1)]:
        mu,ind,tied=moments([r]*n)
        assert mu==F(12,7)*minimum*n and tied==0
        # Exact integer mass of a multinomial count exceeding 12 M / 7.
        denominator=7**n
        high=equal=low=0
        for j in range(n+1):
            for k in range(n+1-j):
                other=n-j-k
                mass=comb(n,j)*comb(n-j,k)*2**j*3**k*2**other
                sent=j*r[0]+k*r[2]+other*r[5]
                if sent>mu:high+=mass
                elif sent<mu:low+=mass
                else:equal+=mass
        assert high+low+equal==denominator
        examples[tag]=dict(links=n,per_link=r,minimum=minimum*n,mean=mu,independent=ind,
                            balanced=tied,over=F(high,denominator),at=F(equal,denominator))
    return dict(permutations=sum(5040//v for v in [720,120,24,6,2,1,1]),examples=examples,
            reverse=dict(k=2,mean=mean,independent=iid,balanced=mix))

if __name__=='__main__':
    assert __debug__
    values=audit()
    print('PASS',values['reverse'])
    for key,z in values['examples'].items():print(key,z['mean'],float(z['over']))
