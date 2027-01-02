"""Differentiate a Newton interpolant on an integer grid."""
from fractions import Fraction as F
from math import prod


if __name__=="__main__":
    sites = [F(1,3),F(1,2),F(4,5)]
    n = 5+4*len(sites)
    for s in (-1,1):
        vals = []
        for x in range(n+1):
            t = 2*s*x*(1-x)*prod((x-a)**2/(1-a)**2 for a in sites)
            vals.append(x*((t+F(1,2))**2+F(3,4)))
        for u in (0,1,*sites):
            y,d = vals[:],0
            w,v = F(1),F(0)
            total = 0
            for k in range(n+1):
                total += y[0]*w
                d += y[0]*v
                w,v = w*(u-k)/(k+1),(w+v*(u-k))/(k+1)
                y = [b-a for a,b in zip(y,y[1:])]
            assert total==u and d==(1-2*s if u==1 else 1)
    print("values and derivatives checked")
