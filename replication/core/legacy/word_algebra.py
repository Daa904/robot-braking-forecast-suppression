"""Portable exact coefficients for a rectangle of stationary six-bit loss laws.

The 0th bit is slot 1. The sign of a weighted difference is certified by
normalized Bernstein coefficients of its numerator. Standard library only.
"""
from collections import Counter
from itertools import product
from fractions import Fraction as F
from functools import lru_cache
from math import comb,prod
from argparse import ArgumentParser
from pathlib import Path
import json

POS=tuple(product(range(7),range(6)))
RATES=(2,5)
PERSIST=(70,95)

def word_mass(word,p,a):
    transition=((1-p*(1-a)/(1-p),p*(1-a)/(1-p)),(1-a,a))
    bits=[(word>>k)&1 for k in range(6)]
    return (1-p,p)[bits[0]]*prod(transition[v][w] for v,w in zip(bits[:-1],bits[1:]))

def raw(word):
    # Multiply by (1-p)^5. A transition becomes a bilinear polynomial.
    seq=[(word>>k)&1 for k in range(6)]
    d={(0,0):1}
    for k,v in enumerate(seq):
        tmp=Counter()
        for r,q in enumerate(RATES):
            for g,a in enumerate(PERSIST if k else (None,)):
                if not k: weight=(100-q,q)[v]
                elif seq[k-1]: weight=(100-q)*(a if v else 100-a)
                elif v: weight=q*(100-a)
                else: weight=100*(100-q)-q*(100-a)
                for (i,j),n in d.items():
                    tmp[i+r,j+g]+=n*weight
        d=tmp
    return tuple(d[key] for key in POS)

@lru_cache(None)
def columns():
    return tuple(tuple(row) for row in zip(*(raw(w) for w in range(64)),strict=True))

def normalized(diff,divisor):
    assert len(diff)==64 and divisor>0
    return [F(sum(n*w for n,w in zip(diff,col,strict=True)),divisor*sum(col)) for col in columns()]

def test():
    # A 7 by 6 rectangular unisolvent grid certifies all word polynomials.
    for r,g in POS:
        u,v=F(r,6),F(g,5)
        p=(2+3*u)/100
        a=(70+25*v)/100
        mono=tuple(u**i*(1-u)**(6-i)*v**j*(1-v)**(5-j) for i,j in POS)
        for w,coeff in enumerate(zip(*columns(),strict=True)):
            expand=sum(b*t for b,t in zip(coeff,mono,strict=True))/100**11
            assert expand==word_mass(w,p,a)*(1-p)**5
    assert all(sum(z)>0 and min(z)>=0 for z in columns())
    return len(POS)*64

def check_file(path):
    obj=json.loads(Path(path).read_text(encoding='utf8'))
    for name,rec in obj.items():
        data=normalized(rec['word_difference'],rec['denominator'])
        assert [str(x) for x in data]==rec['coefficients']
        assert sum(x>=0 for x in data)==rec['nonnegative']
        print(name,'per 1000 range',min(map(float,data))*1000,max(map(float,data))*1000,
              'positive or zero coefficients',rec['nonnegative'])
if __name__=='__main__':
    cli=ArgumentParser()
    cli.add_argument('certificate',nargs='?')
    opt=cli.parse_args()
    print('PASS',test(),'identities')
    if opt.certificate:
        check_file(opt.certificate)
