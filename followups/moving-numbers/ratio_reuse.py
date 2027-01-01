"""Implement operations directly on numerator and denominator populations."""
from fractions import Fraction as Q
from itertools import product


def add(x,y):
    r,s=x
    u,v=y
    return r*v+s*u,s*v


def times(x,y):
    r,s=x
    u,v=y
    return r*u,s*v


def read(z):
    return Q(*z)


if __name__=="__main__":
    inputs=list(product(range(6),range(1,7)))
    for x,y in product(inputs,repeat=2):
        assert read(add(x,y))==read(x)+read(y)
        assert read(times(x,y))==read(x)*read(y)
    print("complete input pairs",len(inputs)**2)
    x=(1,1)
    for _ in range(6):
        x=add(x,x)
    print("repeated doubling",x)
    x=(3,3)
    for _ in range(6):
        x=times(x,x)
    print("constant one, decimal digits per count",len(str(x[0])))
