"""Test skew, dependent disturbances without the two-height motion formula."""
from fractions import Fraction as Q
from random import Random
from speed_reader import label, recover


if __name__=="__main__":
    rng=Random(220)
    # Weights of the two negative-label positions and the positive-label one.
    for _ in range(500):
        a=Q(rng.randint(-20,20),80)
        b=Q(rng.randint(-300,300),10)
        r=Q(rng.randint(-100,100),200)
        y=Q(rng.randint(-100,100),5)
        t=0
        for prob,w,v0 in ((Q(1,3),a*(1+r),2*y),(Q(2,3),a*(1-r/2),-y)):
            for m,x in [(Q(1,2),-Q(1,2)),(Q(1,4),0),(Q(1,4),1)]:
                u=x+w
                t+=prob*m*label(u)*(v0+b*u)
        assert t==b
    print("dependent skew disturbances",500)
    # Pure division fails uniformly close to zero.
    for k in (10,100,10000):
        a=Q(1,k)
        p=7*a+Q(1,100)
        assert p/a-7==Q(k,100) and recover(a,p,7)==7
        print("division error at",a,p/a-7)
