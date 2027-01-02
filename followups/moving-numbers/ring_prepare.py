"""Recover a packet with one extra fair heavy after doubling."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from ring_packet import packet, counts, fifth


def prep(x):
    i,a,b,c=x
    return [packet(2*i,2*a,2*b+u,2*c+1-u) for u in (0,1)]


def summary(x,n):
    readings=[fifth(w,n) for w in prep(x)]
    i,a,b,c=x
    w=2*(i+a+2*(b+c))+2
    return w,F((i+a)*(w-1),n),*(sum(t)/2 for t in zip(*readings))


def invert(w,slope,s,j,n):
    # Unit rates, absolute bias one. The last two readings are contrasts.
    L=2*n*slope/(w-1)
    H=(w-L)/2
    a=j*n*n/(H*(L-H))
    bc=(s*n*n/(L-6*n-19*(H-2))-(H-1)/2)/4
    h=(H-1)/2
    z=h*h-4*bc
    gap=isqrt(int(z))
    assert gap**2==z
    out=L/2-a,a,(h+gap)/2,(h-gap)/2
    assert all(v==int(v)>=0 for v in out)
    return tuple(map(int,out))


if __name__=="__main__":
    tested=0
    for n in (5,6,17):
        for x in product(range(7),repeat=4):
            answer=invert(*summary(x,n),n)
            assert answer==x[:2]+tuple(sorted(x[2:],reverse=True))
            tested+=1
    print("packet and ring checks",tested)
    for x in [(1,0,0,0),(0,1,0,0),(0,0,2,1),(1,1,1,1)]:
        print("input, readings",x,*summary(x,5))
