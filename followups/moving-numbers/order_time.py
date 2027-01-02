"""Exact CDF terms a*t**k*exp(-j*t) and integrals of the survival function."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, exp, fsum


def terms(z):
    return tuple(sorted((j,k,v) for (j,k),v in z.items() if v))


LIGHT=((0,0,F(1)),)
HEAVY=LIGHT+((1,0,F(-1)),)


def multiply(a,b):
    z=defaultdict(F)
    for j,k,u in a:
        for r,s,v in b:
            z[j+r,k+s]+=u*v
    return terms(z)


def wait(f):
    z=defaultdict(F)
    for j,k,a in f:
        if j==1:
            z[1,k+1]+=a/(k+1)
        else:
            q=a/(1-j)
            for l in range(k,-1,-1):
                z[j,l]+=q
                if l==0:
                    z[1,0]-=q
                q=-l*q/(1-j)
    return terms(z)


@lru_cache(None)
def cdf(w):
    if len(w)==1:
        return HEAVY if w[0] else LIGHT
    n=len(w)//2
    assert 2*n==len(w)
    return wait(multiply(cdf(w[:n]),cdf(w[n:])))


def mean(f):
    assert f[0]==(0,0,1)
    return -sum((a*factorial(k)/j**(k+1) for j,k,a in f if j),F(0))


def value(f,t):
    return fsum(float(a)*t**k*exp(-j*t) for j,k,a in f)


if __name__=="__main__":
    for bits in ("1100","1010","11110000","10101010"):
        f=cdf(tuple(map(int,bits)))
        print(bits,"mean",mean(f),"by t=3",round(value(f,3),8))
    for n in (2,4,8):
        laws={cdf(x) for x in product((0,1),repeat=n)}
        print(n,"distributions and distinct means",len(laws),len(set(map(mean,laws))))
