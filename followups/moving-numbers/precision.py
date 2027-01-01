"""Exact finite-depth error budgets and illustration of resolution costs."""
from fractions import Fraction as F
from math import isqrt


def choose(L,N):
    T=L
    # 1/epsilon is the ceiling of 24 T² sqrt((30T)^L N^(L+1)).
    q=24**2*T**4*(30*T)**L*N**(L+1)
    return isqrt(q-1)+1


def check(L,N,den):
    T=L
    e=F(1,den)
    r=4*e*T
    c=T*(2+5*T)
    assert e<=F(1,16*T*T)
    assert F(1,2)+e*c*r<1
    assert 2*e*T**3*r<1 and 4*e*T**2*r<1
    err=e*c*r
    for j in range(1,L+1):
        err=err/4+e*T**3*r**(2*j-1)/2+e*c*r
        assert err<=40*e**2*T**4
    gain=F(4,e)**L*(F(15*N,8))**(L+1)
    budget=80*e**2*T**4*(16*T)**L*F(15*N,8)**(L+1)
    assert gain*2*r**L*err<=budget<=F(25,96)<F(1,2)
    return gain,(F(1,2)-budget)/gain


for L in range(1,10):
    for N in range(1,65):
        check(L,N,choose(L,N))
print("exact bootstrap and rounding budget checks",9*64)
for L,N in [(1,2),(2,3),(3,3),(4,5),(8,10)]:
    den=choose(L,N)
    gain,noise=check(L,N,den)
    print("depth, amplitude capacity, inverse coupling, gain, safe error below",
          L,N,den,f"{float(gain):.5e}",f"{float(noise):.5e}")
