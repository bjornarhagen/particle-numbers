"""Check all pairs directly and the exact variances for the simplest two-point example."""
from itertools import combinations
from fractions import Fraction as F
from math import isqrt, ceil
from functools import lru_cache
from unforced_weight import transitions
from one_view import weight
from one_exposure import packets, moments
from exposure_resolution import gap


@lru_cache(None)
def law(x,q):
    total=q
    mass=[F(0)]*15
    mass[weight(x)]=F(q)
    for y,r in transitions(x):
        total+=r
        for i,p in enumerate(law(y,q)):
            mass[i]+=r*p
    return tuple(z/total for z in mass)


def lower(x,y,q):
    p,r=law(x,q),law(y,q)
    assert sum(p)==sum(r)==1
    scale=10**16
    # Round each square root down to give a certified lower bound.
    a=sum(isqrt(int(u*v*scale**2)) for u,v in zip(p,r))
    assert a<scale
    return ceil(F(49,50)**2/(2*(1-F(a,scale))))


if __name__=="__main__":
    for q in (1,2,5):
        pairs=list(combinations(packets(10),2))
        for known in (False,True):
            d,x,y=gap(10,q,known)
            assert d==min(abs(moments(a,q)[0]-moments(b,q)[0]) for a,b in pairs
                          if not known or weight(a)==weight(b))
            assert moments(y,q)[0]-moments(x,q)[0]==d
    for x in ((1,0,1,1),(0,1,1,1)):
        m,v=moments(x,1)
        print("mean, variance at unit rate",m,v-m*m)
    print("unordered pairs per check",len(pairs))
    for q in (1,4):
        for same in (False,True):
            d,x,y=gap(10,q,same)
            print("clock, known start, necessary observations",q,same,lower(x,y,q))
    hard=((0,6,3,1),(1,5,3,1))
    grid=[F(1,4),F(1,2),1,2,3,4,5,8,10,16,32,64]
    for x in hard:
        for q in grid:
            assert tuple(sum(i**k*p for i,p in enumerate(law(x,q))) for k in (1,2))==moments(x,q)
    print("best necessary bound in grid",min((lower(*hard,q),q) for q in grid))
