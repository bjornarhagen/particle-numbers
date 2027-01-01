"""Exact geometry bounds for the improved calibration and the zero control."""
from fractions import Fraction as Q
from math import isqrt
from itertools import permutations


def check(T,N):
    n=N**(T+1)
    D=max(16*T,1+isqrt((33+8*T)*n-1))
    e=Q(1,D)
    r=4*e*T
    M=1+e/(4*(2*e/15))
    assert M==Q(23,8)
    assert 1+14*e*T*r<=Q(39,32)
    assert 1+2*e*T*r+Q(16,5)+4*e*T*r<=Q(9,2)
    assert Q(3,4)*Q(5,4)**2/(1-r*r)<=Q(5,4)
    direct=Q(3,4)*Q(5,4)**2*sum(r**(2*j) for j in range(T))
    reaction=T*Q(1,2)*Q(9,2)*Q(2,15)
    x=M*e*e*(Q(5,4)+Q(3*T,10))
    assert (direct+reaction)*M*e*e<=x
    assert n*x<=Q(1,9)
    b=Q(15,8)*n*x/(1-x)
    assert b<=Q(15,64)
    G=Q(4*D)**T*Q(15*N,8)**(T+1)
    return D,G,(Q(1,2)-b)/G


for t in range(1,17):
    for N in range(1,100):
        check(t,N)
print("exact finite sums and calibration inequalities",16*99)
for t,N in [(1,2),(2,3),(3,3),(4,5),(8,10)]:
    d,g,err=check(t,N)
    print(t,N,d,f"{float(g):.5e}",f"{float(err):.5e}")
count=0
for t in range(2,8):
    for slots in permutations(range(t)):
        bad=[j for j in range(1,t) if 2*slots[j]+1<2*slots[j-1]]
        assert bool(bad)==(slots!=tuple(range(t)))
        count+=bool(bad)
print("disordered slot permutations with an adjacent obstruction",count)
