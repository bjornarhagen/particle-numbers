"""List individual children and branches through three layers. Include a ratio trap."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from capped_growth import moments


def paths(letters,N,k):
    if k==0:
        yield len(letters),Q(1)
        return
    children="".join("IABBB" if i=="B" else "IAB" for i in letters)
    m=len(children)
    h=min(m,N)
    for y in combinations(children,h):
        for v,p in paths(y,N,k-1):
            yield Q(m,h)*v,p/comb(m,h)


if __name__=="__main__":
    L=((1,1,1),(1,1,1),(1,1,3))
    for N in (1,2):
        for i,x in enumerate("IAB"):
            v=list(paths(x,N,3))
            e=sum(a*p for a,p in v)
            b=sum(a*a*p for a,p in v)
            assert moments(L,tuple(int(i==j) for j in range(3)),N,3)==(e,b/e**2-1)
    top=list(paths("B",1,2))
    bottom=list(paths("I",1,2))
    ratio=sum(x*p*q/y for (x,p),(y,q) in product(top,bottom))
    assert ratio!=Q(21,11)
    print("expectation of ratio versus ratio of expectations",ratio,Q(21,11))
