"""Recover early coefficients directly from the full exponential polynomials."""
from fractions import Fraction as F
from math import factorial
from order_time import cdf
from time_signature import types


def at(f,n):
    return sum((a*F((-j)**(n-k),factorial(n-k)) for j,k,a in f if k<=n),F(0))


if __name__=="__main__":
    checked=0
    for w,(m,parts) in types(4,4):
        full=cdf(w)
        assert at(full,m-1)==0
        assert tuple(at(full,m+k) for k in range(4))==parts
        checked+=1
    print("full distributions independently checked",checked)
