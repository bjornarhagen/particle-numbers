"""Dimensionless completion time J with equal pair rates, unit volume."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, log


@lru_cache(None)
def mean(i,j):
    # i identities, j disjoint BB events left to make.
    if i==1 and j==0:
        return Q(0)
    a=comb(i,2)
    b=comb(2*j,2)
    future=Q(1)
    if a:
        future+=a*mean(i-1,j)
    if b:
        future+=b*mean(i+1,j-1)
    return future/(a+b)


def clear(n):
    return 2*(1-Q(1,n))


def pair_time(m):
    return sum((Q(1,j*(2*j-1)) for j in range(1,m+1)),Q(0))


if __name__=="__main__":
    for i in range(1,26):
        for j in range(26):
            assert mean(i,j)<=pair_time(j)+clear(i+j)
            if j:
                assert mean(i,j)>=pair_time(j)+1
    for i,j in ((1,1),(3,1),(1,4),(9,4),(17,8),(33,16)):
        print("i, BB events, exact mean rounded, upper",i,j,format(float(mean(i,j)),".7f"),
              format(float(pair_time(j)+clear(i+j)),".7f"))
    print("99 percent deadline multiplier",format(log(1200)+log(2400),".7f"))
