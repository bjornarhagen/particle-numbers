"""Calibration ambiguity and midpoint error using exact fractions."""
from fractions import Fraction as Q
from math import prod
from itertools import product


def estimate(angles,lo,hi):
    u=prod(angles)
    m=max(lo,*map(abs,angles))
    return (u/hi**len(angles)+u/m**len(angles))/2


if __name__=="__main__":
    lo,hi=Q(9,10),Q(6,5)
    for n in range(1,6):
        worst=Q(0)
        bound=(1-(lo/hi)**n)/2
        for d in (lo,1,hi):
            for x in product((-1,Q(-1,4),0,Q(1,3),1),repeat=n):
                worst=max(worst,abs(prod(x)-estimate([d*v for v in x],lo,hi)))
        assert worst==bound
        assert abs((lo/hi)**n-estimate([lo]*n,lo,hi))==bound
        print(n,"worst error",worst)
