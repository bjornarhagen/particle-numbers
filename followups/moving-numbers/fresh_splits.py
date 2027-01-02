"""Prespecified neighbouring light splits at original weights 11 and 12."""
from fractions import Fraction as F
from math import isqrt, ceil, prod, inf
from statistics import median
from collections import Counter
from change_stock import mass
from one_view import weight


def cases(w):
    for h in range((w-1)//2+1):
        for c in range(h//2+1):
            for i in range(w-2*h):
                a=w-2*h-i
                yield (i,a,h-c,c),(i+1,a-1,h-c,c)


def affinity(p,q):
    assert len(p)==len(q) and sum(p)==sum(q)==1
    if p==q:
        return F(1),F(1)
    scale=10**25
    low=0
    for a,b in zip(p,q):
        assert min(a,b)>=0
        low+=isqrt(int(a*b*scale**2))
    high=low+len(p)
    assert high<scale
    return F(low,scale),F(high,scale)


def price(pairs,law):
    intervals=[affinity(law(x),law(y)) for x,y in pairs]
    lower,upper=(prod(a[i] for a in intervals) for i in (0,1))
    if lower==1:
        return (inf,)*4
    sufficient=ceil(F(461,100)/(1-upper))
    necessary=ceil(F(49,50)**2/(2*(1-lower)))
    assert all(weight(x)==weight(y) for x,y in pairs)
    material=sum(weight(x) for x,y in pairs)
    particles=sum(max(sum(x),sum(y)) for x,y in pairs)
    return (material*sufficient,particles*sufficient,sufficient*len(pairs),necessary*len(pairs))


def add(x,p):
    i,a,b,c=x
    return i,a,b+p,c+p


def fixed(x,y,q=2):
    samples=[(add(x,p),add(y,p)) for p in (0,1,2)]
    return [price([a],lambda z:mass(z,q)) for a in samples]+[price(samples[:2],lambda z:mass(z,q))]


def group(x):
    _,_,b,c=x
    h=b+c
    z=(b-c)**2
    return 'small' if h<2 else 'raw square' if h==z else 'added square' if h+2==z else 'other'


if __name__=="__main__":
    all_rows=[]
    for w in (11,12):
        rows=[(x,fixed(x,y)) for x,y in cases(w)]
        print("weight and cases",w,len(rows))
        all_rows+=rows
    for label in ('small','raw square','added square','other'):
        subset=[r for x,r in all_rows if group(x)==label]
        print(label,len(subset),"raw beats one by weight, by particles",
              *(sum(r[0][j]<r[1][j] for r in subset) for j in (0,1)))
    for j in range(4):
        data=[r[j] for x,r in all_rows]
        ok=[v for v in data if v[0]<inf]
        print(j,"covered, median weight, worst finite weight, particles, trials",
              len(ok),median(v[0] for v in ok),*(max(v[k] for v in ok) for k in (0,1,2)))
    print("best price indices",sorted(Counter(min(range(4),key=lambda i:r[i][0]) for x,r in all_rows).items()))
