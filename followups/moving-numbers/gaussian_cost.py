"""Exact Gaussian overlap bound at finite sample sizes, no rare-event simulation."""
from math import log, exp, log1p, erfc, sqrt


def certificate(R,M,N):
    L=log(N)
    d=R*M/(R*R+2*(L+log(L)))
    q=erfc(sqrt(L+log(L)))
    overlap=exp(N*log1p(-q/(1-q)))
    return d,q,overlap


if __name__=="__main__":
    for k in (2,3,6,12,25,100):
        N=10**k
        d,q,overlap=certificate(1.,1.,N)
        assert 0<d<1 and 0<overlap<=1 and q*N<1
        print("10^",k,"slope",round(d,6),"product overlap at least",
              round(overlap,6),"risk at least",round(d*overlap,6),
              "scaled",round(d*overlap*log(N),6))
