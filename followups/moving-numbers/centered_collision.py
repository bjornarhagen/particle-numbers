"""Construct indistinguishable whole outputs and test corrupted ratios."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from centered_range import read


if __name__=="__main__":
    # Four equiprobable entries duplicate the negative lobe.
    xs=[Q(-1,2),Q(-1,2),0,1]
    cloud0=[(x+y,y) for x,y in product(xs,repeat=2)]
    cloud1=[(x+y,-y+(x+y)) for x,y in product(xs,repeat=2)]
    assert sorted(cloud0)==sorted(cloud1)
    assert sum(xs)==0
    print("same distributions, centered Y, different b",len(cloud0))
    rng=Random(224)
    runs=0
    for _ in range(100):
        r=Q(rng.randint(750,999),1000)
        b=Q(rng.randint(-70,70),10)
        e=(1-r)/10
        data=[(Q(1,3),r*Q(rng.randint(-100,100),100),y) for y in (-3,1,2)]
        n,d=read(r,b,data)
        for i,j in product((-e,e),repeat=2):
            assert abs((n+i)/(d+j)-b)<=(1+abs(b))*e/(1-r-e)
            runs+=1
    print("noisy divisions",runs)
