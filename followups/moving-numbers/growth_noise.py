"""Exact overlap and variance for independent loss of newly made blocks."""
from fractions import Fraction as Q
from math import comb


def law(h):
    return [Q(comb(4*h,j),2**(4*h)) for j in range(4*h+1)]


def step(dist):
    out=[Q() for _ in range(4*(len(dist)-1)+1)]
    for n,p in enumerate(dist):
        for j,q in enumerate(law(n)):
            out[j]+=p*q
    return out


def overlap(u,v):
    return sum(map(min,u,v))


if __name__=="__main__":
    u,v=law(1),law(2)
    lower=overlap(u,v)
    for k in range(1,4):
        if k>1:
            u,v=map(step,(u,v))
        for h,z in ((1,u),(2,v)):
            mu=sum(i*q for i,q in enumerate(z))
            var=sum((i-mu)**2*q for i,q in enumerate(z))
            assert mu==h*2**k and sum(z)==1
            assert var/4**k==h*Q(1,2)*(1-Q(1,2**k))
        now=overlap(u,v)
        assert now>=lower
        print("k, overlap, best equal-prior error",k,round(float(now),7),round(float(now/2),7))
        lower=now
    print("universal error floor",overlap(law(1),law(2))/2)
