"""Polynomials agreeing at finitely many selected points."""
from fractions import Fraction as F
from math import prod


def response(x,sign,sites):
    t = sign*2*x*(1-x)*prod(((x-a)/(1-a))**2 for a in sites)
    return x*(1+t+t*t)


if __name__=="__main__":
    sites = [F(1,3),F(1,2),F(4,5)]
    for sign in (-1,1):
        assert all(response(x,sign,sites)==x for x in [0,1]+sites)
        print("sign, slope at one",sign,1-2*sign)
    assert (F(1,2)+F(2,8))**2==(F(1,2)-F(10,8))**2
    print("a gap alone can miss the sign")
