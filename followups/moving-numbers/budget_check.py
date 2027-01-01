"""Separate cellwise upper certificates via a square completion."""
from fractions import Fraction as Q
from random import Random


def integrate(n):
    r=Random(123)
    dx=Q(2,n)
    for _ in range(100):
        heights=[r.randint(0,r.randrange(1,20)) for i in range(n)]
        heights[0]+=1
        u=[Q(h,sum(heights))/dx for h in heights]
        E=dx*sum(p**2 for p in u)
        A=dx*sum(p*(-1+dx*(2*i+1)/2) for i,p in enumerate(u))
        if E<=Q(2,3):
            assert A**2<=(E-Q(1,2))*Q(2,3)
        else:
            assert abs(A)<=1-4/(9*E)
    return 100


print("random unit-area piecewise constants within bounds",sum(integrate(n) for n in [3,7,24,64]))
