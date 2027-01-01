"""Finite moment matching with averages, followed by a term the windows miss."""
from fractions import Fraction as Q
from math import comb
from triples import dot, inverse


def row(r,m):
    return [r**(2*j)/Q(2*j+1) for j in range(m)]


if __name__=="__main__":
    for m in range(1,9):
        # Family of symmetric windows in a rescaled central plateau.
        radii=[Q(j,m) for j in range(1,m+1)]
        w=inverse([row(r,m) for r in radii])[0]
        assert [dot(w,v) for v in zip(*(row(r,m) for r in radii))]==[1]+[0]*(m-1)
        leak=dot(w,[row(r,m+1)[-1] for r in radii])
        assert leak
        print("windows, first missed power, coefficient",m,2*m,leak)
