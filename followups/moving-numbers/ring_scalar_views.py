"""All unital real readings and a three-component reading retaining a nilpotent."""
from fractions import Fraction as F
from itertools import product
from ring_split_parameters import build


def readings(a,c):
    l = a+(1-a)*c
    for x in (1,0,-l):
        y = (x*x-a)/(1-a)
        yield (1,x,x,y,y)


def truncated(x,y):
    return tuple(sum(x[i]*y[j-i] for i in range(j+1)) for j in range(3))


def lifted(a,v):
    # Polynomial coordinates in the basis 1, e, e^2 with e^3 = 0.
    return ((1,0,0),(0,0,v),(0,0,-v),(-a/(1-a),v,0),(-a/(1-a),-v,0))


if __name__ == "__main__":
    for a,c in ((F(1,6),F(1,2)),(F(1,10),F(2,3))):
        vals = tuple(readings(a,c))
        assert len(set(vals))==3 and sum(min(z)>=0 for z in vals)==1
        for v in (0,F(1,10),F(-1,10)):
            t = build(a,c,v)
            r = lifted(a,v)
            for x,y in product(range(5),repeat=2):
                for w in vals:
                    assert w[x]*w[y] == sum(m*z for m,z in zip(t[x][y],w))
                assert truncated(r[x],r[y]) == tuple(
                    sum(m*z[j] for m,z in zip(t[x][y],r)) for j in range(3))
        print("three scalar readings",*(tuple(map(str,w)) for w in vals))
