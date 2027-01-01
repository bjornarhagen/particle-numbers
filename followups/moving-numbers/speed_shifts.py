"""Exercise the functional constraints without assuming a bound on F."""
from fractions import Fraction as Q


if __name__=="__main__":
    for j in (10,20,40,80,160):
        # If one limiting trace varies by 1 across [0,1], at least one
        # hop of size 4/n has discrepancy 4/n or larger.
        n=4*j
        assert n%2==0
        step=Q(4,n)
        assert sum(step for _ in range(j))==1
        required=2**(n//2)*step/2
        print("tail index and minimum coefficient for unit change",n,float(required))
    # A small relative speed uncertainty still permits independent local shifts.
    for s in (Q(-1024),Q(-1,100),Q(1,10000),Q(2)):
        for r in (Q(9999,10000),Q(10001,10000)):
            t=s*r
            a=(s+t)/2
            delta=(s-t)/(s+t)
            assert abs(delta)<Q(1,10000)
            assert a*(1+delta)==s and a*(1-delta)==t
    print("open neighborhoods of both signs")
