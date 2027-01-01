"""Check the exact compatible pair and the simple log-order ambiguity."""
from math import erfc, sqrt, log, log1p, exp
from fractions import Fraction as Q
from itertools import product


if __name__=="__main__":
    z=[Q(i,10) for i in range(-10,11)]
    for b in (Q(1,2),Q(1,20),Q(1,100)):
        first=sorted((x+y,b*(x-y)) for x,y in product(z,z))
        second=sorted((x+y,-b*(x-y)) for x,y in product(z,z))
        assert first==second
    print("swapped grid points",len(first))
    for R in (1.25,2.,3.):
        r=R-1
        M=1.
        sg=.7
        c=M/(2*r)
        N=10**8
        L=log(N)
        d=c*r*r/(r*r+2*sg**2*(L+log(L)))
        a2=sg**2*d/(c-d)
        assert abs(d*sg**2+(d-c)*a2)<1e-12 and c*r+2*d<=M+1e-12
        q=erfc(r/sqrt(2*a2))
        overlap=exp(N*log1p(-q/(1-q)))
        assert overlap>.99
        print("R, hidden slopes +/-, overlap at least",R,round(d,6),round(overlap,6))
