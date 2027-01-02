"""Recover signs of the rate inequalities from arbitrary asymmetric discrete laws."""
from itertools import product
from fractions import Fraction as F


def dist(n):
    return [(F(i,n),F(j,n),F(n-i-j,n)) for i in range(n+1) for j in range(n-i+1)]


def contact(x,y,weights):
    return sum(a*b*c for a,b,c in zip(x,y,weights))


def approach(x,y,sites):
    return sum(a*b*abs(i-j) for i,a in zip(sites,x) for j,b in zip(sites,y))


if __name__=="__main__":
    sites=(-2,1,5)
    weights=(2,7,3)
    count=0
    for x,y in product(dist(8),repeat=2):
        k=lambda a,b:contact(a,b,weights)
        v=lambda a,b:approach(a,b,sites)
        g=k(x,x)+k(y,y)-2*k(x,y)
        d=2*v(x,y)-v(x,x)-v(y,y)
        assert g==sum(c*(a-b)**2 for a,b,c in zip(x,y,weights))
        assert d==2*(3*(x[0]-y[0])**2+4*(x[2]-y[2])**2)
        assert (g==0)==(d==0)==(x==y)
        count+=1
    print("unconstrained pairs checked",count)
