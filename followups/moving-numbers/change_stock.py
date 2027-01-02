"""A stock intervention chosen for the already specified pair of weight-ten packets."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, ceil
from one_view import weight
from unforced_weight import transitions

GRID=(F(1,4),F(1,2),1,2,3,4,5,8,10,16,32,64)


@lru_cache(None)
def mass(x,q):
    z=[F(0)]*(1+weight(x))
    z[-1]=F(q)
    total=q
    for y,r in transitions(x):
        total+=r
        for j,m in enumerate(mass(y,q)):
            z[j]+=r*m
    return tuple(a/total for a in z)


def bounds(p,q):
    x,y=(0,6,2+p,p),(1,5,2+p,p)
    a,b=mass(x,q),mass(y,q)
    assert sum(a)==sum(b)==1
    scale=10**18
    lo=sum(isqrt(int(u*v*scale**2)) for u,v in zip(a,b))
    hi=lo+len(a)
    assert hi<scale
    return ceil(F(49,50)**2/(2*(1-F(lo,scale)))),ceil(F(461,100)/(1-F(hi,scale)))


if __name__=="__main__":
    for p in (0,1,2):
        rows=[(bounds(p,q)[1],q,bounds(p,q)[0]) for q in GRID]
        sufficient,q,needed=min(rows)
        print("added pairs, best q by sufficient bound, lower, upper, bounds at q=4",
              p,q,needed,sufficient,bounds(p,4))
