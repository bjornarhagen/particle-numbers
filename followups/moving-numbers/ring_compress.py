"""Light aggregation using local occupancy and the span of adjacent tags."""
from fractions import Fraction as F
from ring_affinity import exp_bracket
from ring_merge import invsqrt
from ring_unit import unit


def aggregate(n,m):
    # Time 3, radius 24. The rate-one Poisson tail uses exp(1)<3.
    lo,_=exp_bracket(F(3,2))
    mean=1/(1-1/lo)
    escaped=m*F(9,25)**25
    return escaped+F(3,5)*(48+98*mean)*invsqrt(F(n,8)-3)


if __name__=="__main__":
    m=2**20+1
    for n in (10**8,10**10,10**12):
        early=aggregate(n,m)
        x,y=unit(n,m,early)
        risk=(6*x+(1-y)**6)/2
        print(n,"merge failure, even upper, odd lower, six-copy bound",
              *[float(v) for v in (early,x,y,risk)])
    assert risk<F(95,10000)
