"""Enclose n^(-j/5) and mapped wavelengths with rational arithmetic."""
from fractions import Fraction as F
from optical_prediction import observed, synthetic, select
import sys


def power(n,j):
    a,b = 0,10**18
    while b-a>1:
        m = (a+b)//2
        if m**5*n**j<=10**90:
            a = m
        else:
            b = m
    return (F(a,10**18),F(b,10**18))


def cross_bounds(n,j):
    # Odds of a mapped point relative to the point at level 5.
    a,z,u,x = (power(i,j) for i in (3,8,5,n))
    return [(a[t]-x[1-t])*(u[t]-z[1-t])/((x[1-t]-z[t])*(a[1-t]-u[t])) for t in (0,1)]


def certify(w):
    w = list(map(F,w))
    for j in range(9,12):
        worst = F(0)
        for n in (4,6,7):
            l,h = cross_bounds(n,j)
            assert 0<l<h
            for c in (l,h):
                u = c*(w[0]-w[2])/(w[2]-w[-1])
                val = (w[0]+u*w[-1])/(1+u)
                worst = max(worst,abs(val/w[n-3]-1))
        print("exponent",F(j,5),"max upper percent",f"{float(worst)*100:.7f}")
        assert worst<F(1,400)


if __name__=="__main__":
    if sys.argv[1:]==["--fits"]:
        certify(select(observed(sys.stdin.buffer.read(2000001))[1]))
    else:
        assert len(sys.argv)==1
        certify(select(synthetic()))
