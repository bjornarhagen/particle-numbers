"""Exact bounds for an explicit family with vanishing low moments."""
from fractions import Fraction as Q
from math import factorial


def gaps(n,c=Q(1),eps=Q(1,2)):
    assert n>=1 and 0<eps<=1
    q=3*eps/4
    step=Q(1,2*n)
    low=(abs(c)*step/2)**n
    high=q**n/factorial(n)**2/(1-q/(n+1)**2)
    return low,high


def tighter(n,c=Q(1),eps=Q(1,2)):
    lead=Q(1,4*n)**n
    tail=1/(1-3*eps/(4*(n+1)))
    return abs(c)**n*lead,lead*(eps/4)**n/factorial(n)*tail


if __name__=="__main__":
    print("order, exponential lower, coarse upper, sharp upper, gain lower")
    for n in (1,2,4,6,8,16,24,32,48,64):
        a,b=gaps(n)
        h,k=tighter(n)
        assert a==h and k<=b
        print(n,*(f"{float(x):.5g}" for x in (a,b,k,a/k)))
    assert gaps(8)[0]<1000*gaps(8)[1]
    assert tighter(8)[0]>10**11*tighter(8)[1]
