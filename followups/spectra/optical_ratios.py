"""Ideal frequency spacings. No measured wavelengths or external tables."""
from fractions import Fraction as F


def line(m,n,p=2):
    assert n>m>=1 and p>0
    return F(1,m**p)-F(1,n**p)


def signature(m,levels):
    a,*rest = levels
    return tuple(line(m,a)/line(m,n) for n in rest)


def first(m):
    t = F(1,m+1)
    return (2+3*t-t**3)/4


if __name__ == "__main__":
    levels = tuple(range(3,9))
    s = signature(2,levels)
    assert s[0]==F(20,27) and s[2]==F(5,8)
    for n,u in enumerate(s,4):
        assert u==F(5*n*n,9*(n*n-4))
        print("upper level, wavelength relative to first",n,u)
    for m in range(1,51):
        assert signature(m,(m+1,m+2))==(first(m),)
        assert first(m)>first(m+1)
    for j in (2,3,7,11):
        assert s==signature(2*j,[n*j for n in levels])
    print("first-pair absolute tolerance for recognizing lower level 2",min(
        first(1)-first(2),first(2)-first(3))/2)
