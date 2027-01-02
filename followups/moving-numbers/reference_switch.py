"""Use reference parity as a randomized control for unknown shared clock speeds."""
from fractions import Fraction as F
from math import ceil, pi, cos
from clock_mimic import law


def drop(r,q):
    return 1-law(r,q)[2]


def signal2(q,a=2,b=1):
    return (drop(a,q)-drop(b,q))**2


def optimal(a,b,f):
    lo,hi=0,max(a,b,f)
    for _ in range(70):
        q=(lo+hi)/2
        if 2*q**3+(a+b+f)*q*q>a*b*f:
            hi=q
        else:
            lo=q
    return (lo+hi)/2


if __name__=="__main__":
    for rates in ((2,1,3),(4,1,3),(10,5,15)):
        theta=optimal(*rates)
        print("rates and optimal stop",rates,round(theta,9))
    q=2*cos(pi/9)-1
    assert abs(optimal(2,1,3)-q)<1e-12
    assert abs(optimal(10,5,15)-5*q)<1e-12
    for policy in (((F(1),1),),((F(1,2),1),(F(1,2),3))):
        m=sum(p*signal2(s) for p,s in policy)
        print("expected signed statistic, sufficient paired trials",m,ceil(F(922,100)/m**2))
