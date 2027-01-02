"""Four known labels, with an unknown fractional-linear calibration."""
from fractions import Fraction as F
from itertools import combinations
from math import log, sinh
from optical_ratios import line


def cross(values):
    a,b,c,d = values
    return (c-a)*(d-b)/((b-a)*(d-c))


def predicted(ns,p):
    a,b,c,d = map(log,ns)
    def step(u,v):
        return sinh((v-u)*p/2)
    return step(a,c)*step(b,d)/(step(a,b)*step(c,d))


def estimate(values,ns,lo=.1,hi=6):
    # Return None for readings outside this stated search interval.
    y = cross(values)
    if not predicted(ns,lo)<=y<=predicted(ns,hi):
        return None
    for _ in range(60):
        p = (lo+hi)/2
        if predicted(ns,p) < y:
            lo = p
        else:
            hi = p
    return (lo+hi)/2


if __name__ == "__main__":
    ns = (3,4,5,6)
    x = [line(2,n) for n in ns]
    y = [(3*t+2)/(5*t+4) for t in x]
    assert x[0]/x[1]!=(x[0]+1)/(x[1]+1)
    assert cross(x)==cross(y)==cross([1/t for t in x])
    assert abs(estimate(y,ns)-2)<1e-10
    print("ideal cross ratio",cross(x))
    z = [v*v for v in y]
    assert cross(z)!=cross(x)
    print("after an extra square",cross(z))
    for labels in combinations(range(3,9),4):
        for p in (1,2,3,4):
            vals = [line(2,n,p) for n in labels]
            assert abs(estimate(vals,labels)-p)<1e-9
    print("60 labelled recoveries")
