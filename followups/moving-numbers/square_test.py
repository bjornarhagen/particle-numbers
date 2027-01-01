"""Exact positive-reader screening with only the square rows used for fitting."""
from itertools import product
from math import isqrt
from blind_tables import mixing, table


def dot3(z,x):
    return z[0]*x[0]+z[1]*x[1]+z[2]*x[2]


def good_mixed(a,b,opts):
    M=10**14
    lo,hi=(M,M,M),(M,6*M,6*M)
    for _ in range(55):
        lo=(M,*(isqrt(M*dot3(z,lo)) for z in (a,b)))
        hi=(M,*(1+isqrt(M*dot3(z,hi)) for z in (a,b)))
    yes=[]
    for z in opts:
        l=lo[1]*lo[2]-M*dot3(z,hi)
        h=hi[1]*hi[2]-M*dot3(z,lo)
        assert (h-l)*322**3<M*M
        if l<=0<=h:
            yes.append(z)
    return yes


def fit(cap):
    opts=list(product(range(cap+1),repeat=3))
    for a,b in product(opts[1:],repeat=2):
        for u,v in product(good_mixed(a,b,opts),repeat=2):
            yield a,u,v,b


if __name__=="__main__":
    for cap in (1,2):
        hits=list(fit(cap))
        kept=[z for z in hits if mixing(table(z))]
        assert len(kept)==(18 if cap==1 else 439)
        print("cap, positive before mixing, after",cap,len(hits),len(kept))
