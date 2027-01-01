"""Euclidean gain on exact trailing front vectors, including sign changes."""
from math import sin, cos, prod, dist, asin
from random import Random
from edge_minimum import jumps


def bounds(n,d):
    s=sin(d)
    floor=s**(-n)
    upper=floor*s/(d*cos(d))
    return floor,upper


if __name__=="__main__":
    rng=Random(180189)
    for n in (1,2,3,4,6,8,10,12):
        d=1/8
        low,high=bounds(n,d)
        plus=jumps([1]*n,d)[1:]
        minus=jumps([1]*(n-1)+[-1],d)[1:]
        assert abs(2/dist(plus,minus)/low-1)<2e-15
        assert high/low<1.006
        for _ in range(500):
            a=[rng.uniform(-1,1) for _ in range(n)]
            b=[rng.uniform(-1,1) for _ in range(n)]
            assert abs(prod(a)-prod(b))<=high*dist(jumps(a,d)[1:],jumps(b,d)[1:])+1e-13
            # Change the preparation rule by supplying an inverse sine.
            word=[asin(sin(d)*x)/d for x in a]
            assert abs(jumps(word,d)[-1]/sin(d)**n-prod(a))<1e-13
        print("length",n,"sign bound %.7g sharp gain %.7g"%(low,high))
