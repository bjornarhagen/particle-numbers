"""Rigorous affinity bounds for two simple histograms and robust multiplier tests."""
from math import isqrt, factorial,ceil
from fractions import Fraction as F
from ring_stop import law
from ring_gain import enough


def exp_bracket(v,m=40):
    assert 0<v<m+1
    part=sum(F(v**j,factorial(j)) for j in range(m))
    tail=F(v**m,factorial(m))/(1-F(v,m+1))
    return part,part+tail


def necessary(p,r,places=26):
    # Both errors at most 1%. Bound -log(.0396) strictly from below.
    upper=exp_bracket(F(32289,10000))[1]
    assert upper*396<10000
    scale=10**places
    lower=sum(isqrt(int(x*y*scale**2)) for x,y in zip(p,r))
    assert 0<lower<scale
    return 1+(32289*lower)//(20000*(scale-lower))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def multiplier(p,r,places=24):
    # Return rational square-root enclosures.
    scale=10**places
    lo=tuple(F(isqrt(int(y/x*scale**2)),scale) for x,y in zip(p,r))
    return lo,tuple(x+F(1,scale) for x in lo)


def trial_bound(factor):
    assert 0<factor<1
    assert exp_bracket(F(4606,1000))[0]>100
    return ceil(F(4606,1000)/(1-factor))


if __name__=="__main__":
    for q in (F(1,5),F(1,2),F(1),F(2)):
        p,r=[law(5,q,k) for k in ("IIB","IAB")]
        lo,hi=multiplier(p,r)
        factor=max(dot(p,hi),dot(r,[1/x for x in lo]))
        assert necessary(p,r)<trial_bound(factor)
        print("q, necessary, sufficient via multiplier, simple bound",q,
              necessary(p,r),trial_bound(factor),enough(p,r))
