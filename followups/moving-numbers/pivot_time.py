"""Rare mixed encounters in the alternating reference. Rates include a count of available partners."""
from fractions import Fraction as F
from functools import lru_cache
from math import prod


def perfect(h,r):
    return prod(k/(k+r*(k-1)) for k in range(1,h+1))/(1+r)**(h-1)


@lru_cache(None)
def exact(same,other,r):
    if same+other==0:
        return F(1),F(0)
    rate=same+r*other
    assert rate>0
    survival=F(0)
    delay=1/rate
    if same:
        u,v=exact(other,same-1,r)
        survival=same/rate*u
        delay+=same/rate*v
    if other and r:
        delay+=r*other/rate*exact(other-1,same,r)[1]
    return survival,delay


def limit(h):
    ideal=sum(F(1,j) for j in range(1,h+1))
    return ideal+ideal-F(1,h)+(h-ideal)/2+h-1


def two(r):
    if not r:
        return F(5,2)
    return (F(1)+6/(1+r)+F(1,2)+r)/(2+r)


if __name__=="__main__":
    for r in (F(0),F(1,2),F(1,100),F(1,10**6)):
        for h in range(1,17):
            prob,t=exact(h,h-1,r)
            assert prob==perfect(h,r)
            if h==2:
                assert t==two(r)
                print("relative rate, wrong split for two B, mean",r,float(1-prob),float(t))
    for h in range(1,21):
        t=exact(h,h-1,F(1,10**10))[1]
        assert abs(t-limit(h))<F(1,10**6)
    for h in (2,10,100,1000):
        print("count, exact zero, limiting mean",h,float(exact(h,h-1,F(0))[1]) if h<=100 else
              sum(1/j for j in range(1,h+1))*2-1/h,float(limit(h)))
    for h in (2,100,1000,10000):
        print("heavy count, all legal at .0001",h,round(perfect(h,.0001),7))
