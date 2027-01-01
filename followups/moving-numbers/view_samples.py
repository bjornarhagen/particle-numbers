"""Construct the actual observation row and bound its error by separation degree."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
from view_rate import nodes, weights, tails
from triples import inverse, dot


@lru_cache(None)
def interpolation(m):
    t=nodes(m)
    return t,list(zip(*inverse([[x**j for j in range(m+1)] for x in t])))


def design(m,c,delta):
    t,columns=interpolation(m)
    v=weights(m,c,delta)
    w=[dot(z,v) for z in columns]
    gain=sum(map(abs,w))
    assert all(sum(a*x**k for a,x in zip(w,t))==v[k] for k in range(m+1))
    target,_=tails(m,c,delta)
    miss=Q(0)
    # Bound the actual response of this row to the next 12 divided moments.
    for k in range(m,m+12):
        i=k+2*(k%2)
        z=abs(sum(a*x**i for a,x in zip(w,t)))
        miss+=z*3**k*delta**(k+k%2)/(factorial(i)*factorial(k))
    _,last=tails(m+12,c,delta)
    return target+miss+last*gain,gain


if __name__=="__main__":
    for delta in (Q(1,8),Q(3,16)):
        for c in (Q(1,100),Q(1,10),Q(1)):
            rows=[(m,*design(m,c,delta)) for m in range(3,22,2)]
            for k in (10,15,25,40,80):
                eta=Q(1,10**k)
                m,b,g=min(rows,key=lambda z:z[1]+eta*z[2])
                print("delta,c,digits,samples,bias,gain,total bound",delta,c,k,m+1,
                      *(f"{float(v):.4g}" for v in (b,g,b+eta*g)))
