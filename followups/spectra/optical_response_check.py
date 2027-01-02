"""Differentiate the exact interpolant through seven samples."""
from fractions import Fraction as F
from math import prod


def discriminant(x,b):
    v = x+b*x*x-b*x**3
    return -4*(-1-v*v)


if __name__=="__main__":
    grid = [F(j,6) for j in range(7)]
    for b in (0,2):
        total = 0
        for x in grid:
            other = [y for y in grid if y!=x]
            weight = sum(prod(1-y for y in other if y!=z) for z in other)
            total += discriminant(x,b)*weight/prod(x-y for y in other)
        assert total==(8,-8)[b//2]
    assert F(13,5)+F(1,10)==F(14,5)-F(1,10)==F(27,10)
    print("interpolation and margins verified")
