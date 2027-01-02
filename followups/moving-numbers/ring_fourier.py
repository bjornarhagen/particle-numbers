"""A pure Fourier launch. Exact interval proof for both multiplier moments."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from ring_place import placed
from ring_stop import law
from ring_affinity import multiplier,dot,trial_bound

SETTINGS=((F(1,2),F(69,100)),(F(1),F(79,100)))


def cos5(j,z):
    return (F(1),(z-1)/4,(-z-1)/4,(-z-1)/4,(z-1)/4)[j%5]


def offsets(i,j,r,z):
    return (1-(cos5(i,z)+cos5(j,z))/2+r*cos5(i-j,z))/25


def verify(q,r):
    p,a=[law(5,q,s) for s in ("IIB","IAB")]
    lo,hi=multiplier(p,a)
    v=max(dot(p,hi),dot(a,[1/u for u in lo]))
    scale=10**20
    root=isqrt(5*scale**2)
    for z in (F(root,scale),F(root+1,scale)):
        weights={(i,j):offsets(i,j,r,z) for i,j in product(range(5),repeat=2)}
        assert min(weights.values())>=0 and sum(weights.values())==1
        for t,base,m in ((0,p,hi),(1,a,[1/u for u in lo])):
            rows=[placed(i,j,t,q,True) for i,j in weights]
            new=tuple(dot(col,weights.values()) for col in zip(*rows))
            assert dot(new,m)<dot(p,lo)
    return trial_bound(v)


if __name__=="__main__":
    for q,r in SETTINGS:
        print("rate, r, sufficient uniformly over iid shifts",q,r,verify(q,r))
