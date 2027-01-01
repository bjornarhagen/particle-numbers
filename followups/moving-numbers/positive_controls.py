"""Exact arithmetic in a quadratic extension and a mixing failure."""
from fractions import Fraction as Q
from itertools import product
from blind_tables import table, mixing, associative, basis


def mul(x,y):
    a,b=x
    c,d=y
    return a*c+2*b*d,a*d+b*c


if __name__=="__main__":
    I,A,B=basis(3)
    T=table((I,B,B,(1,1,0)))
    assert associative(T) and mixing(T)
    for sign in (-1,1):
        weights=((1,0),(1,0),(0,sign))
        for i,j in product(range(3),repeat=2):
            expected=tuple(sum(u*v[k] for u,v in zip(T[i][j],weights)) for k in range(2))
            assert mul(weights[i],weights[j])==expected
    print("two exact square-root readings, one positive")
    bad=table((I,(0,1,1),(0,1,1),I))
    assert mixing(bad) and not associative(bad)
    def error(x,y):
        return max(abs(1-x*x),abs(1-y*y),abs(x*y-x-y))
    assert min(error(Q(i,24),Q(j,24)) for i,j in product(range(49),repeat=2))==Q(3,4)
    print("mixing counterexample, attained error",error(Q(1,2),Q(1,2)))
