"""Finite sums and telescoping checks for the stopping-time estimates."""
from math import exp, fsum, pi
from fractions import Fraction as Q


if __name__=="__main__":
    mgf=Q(1)
    for j in range(2,201):
        mgf*=Q(j*j,j*j-1)
        assert mgf==Q(2*j,j+1)
    for m in (1,10,100,10000):
        equal=fsum(1/(j*j) for j in range(1,m+1))
        near=fsum(1/(j*(j+2)) for j in range(1,m+1))
        assert 0<pi*pi/6-equal<1/m
        assert abs(near-(.75-.5/(m+1)-.5/(m+2)))<1e-12
        print("minority, mean at zero excess, mean at two excess",m,round(equal,7),round(near,7))
    assert 2*exp(-5.30)<.01
    print("tail bound at 5.30",round(2*exp(-5.30),7))
