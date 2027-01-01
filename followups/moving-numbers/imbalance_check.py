"""Solve the finite recurrence and an independent feasible interval test."""
from fractions import Fraction as Q
from itertools import product


def feasible(p,n,budget,error):
    # If z[j+1] is feasible on an interval, propagate it back to j.
    q=1-p
    lo,hi=-budget,budget
    for _ in range(n):
        lo,hi=max(-budget,(-error-q*hi)/p),min(budget,(error-q*lo)/p)
    return lo<=-1<=hi


if __name__=="__main__":
    count=0
    for p,n,c in product([Q(51,100),Q(3,5),Q(9,10)],range(1,26),map(Q,[1,2,5,1000])):
        r=p/(1-p)
        bound=max(0,(2*p-1)*(r**n-c)/(r**n-1))
        assert feasible(p,n,c,bound)
        if bound:
            assert not feasible(p,n,c,bound*Q(999999,1000000))
        count+=1
    print("exact feasibility comparisons",count)
    # The strict growth restriction matters even for a discrete distribution.
    p=Q(3,5)
    z=-1
    for j in range(100):
        y=-p*z/(1-p)
        assert p*z+(1-p)*y==0
        z=y
    print("magnitude at gap 100",round(float(abs(z))))
