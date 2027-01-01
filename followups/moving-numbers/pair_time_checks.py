"""Exact checks on last-pair exponential tail multipliers."""
from fractions import Fraction as Q
from math import comb
from one_view_time import pair_time, clear


if __name__=="__main__":
    bb=ii=Q(1)
    for m in range(1,121):
        if m>=2:
            rate=comb(2*m,2)
            bb*=Q(rate,rate-1)
        if m>=3:
            rate=comb(m,2)
            ii*=Q(rate,rate-1)
        assert bb==Q(3*m,2*m+1)
        if m>=2:
            assert ii==Q(3*(m-1),m+1)
        assert pair_time(m)==2*sum(Q(1,j) for j in range(m+1,2*m+1))
        assert clear(m)==sum(Q(1,comb(j,2)) for j in range(2,m+1))
    print("harmonic sums and tail factors verified through",m)
