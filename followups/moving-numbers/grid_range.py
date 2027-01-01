"""Predict the direct-reading cutoff via the square-free part of a profile."""
from fractions import Fraction as Q
from math import comb


def trim(p):
    while p and not p[-1]: p.pop()
    return p


def divide(p,q):
    rest=list(p)
    out=[Q(0)]*max(0,len(p)-len(q)+1)
    while len(rest)>=len(q):
        j=len(rest)-len(q)
        out[j]=rest[-1]/q[-1]
        for k,v in enumerate(q): rest[j+k]-=v*out[j]
        trim(rest)
    return out,rest


def cut(mass,h=Q(1)):
    h=Q(h)
    assert h>0 and mass[0] and mass[-1] and min(mass)>=0
    p=list(map(Q,mass))
    a,b=p,[j*x for j,x in enumerate(p) if j]
    while b:
        _,r=divide(a,b)
        a,b=b,r
    q,rem=divide(p,a)
    assert not rem
    radius=h*(len(q)-1)/2
    tilt=h*sum(j*x for j,x in enumerate(q))/sum(q)-radius
    return radius,tilt


if __name__=="__main__":
    for p,h in (([1,1],1),([2,1,0,1],Q(1,2)),([1,0,2],1),
                ([1,4,6,4,1],1),([1,3,3,1],3)):
        print(p,"radius and endpoint coefficient",*cut(p,h))
    for n in range(1,18):
        assert cut([comb(n,j) for j in range(n+1)])==(Q(1,2),0)
        for r in range(1,5):
            a=[comb(n,j)*r**j for j in range(n+1)]
            lifted=[0]*(n*3+1)
            lifted[::3]=a
            assert cut(lifted,Q(1,3))==cut(a)
    print("same profile on finer grid",68)
