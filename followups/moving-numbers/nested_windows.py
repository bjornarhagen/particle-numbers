"""Nested windows and a uniform error guarantee for a fixed signed probe."""
from fractions import Fraction as Q
from math import cos, fsum, pi


def degree(n):
    assert isinstance(n,int) and n>=1
    return 2*(n-1).bit_length()+3


def windows(q):
    assert q>=3 and q%2
    x = [cos(pi*j/q) for j in range(q//2+1)]
    w = []
    for j,t in enumerate(x):
        a = 1/t
        for i,v in enumerate(x):
            if i!=j:
                a *= v*v/(v*v-t*t)
        w.append(a)
    return x,w


def evaluate(b,n):
    # b maps the signed area radius to the measured signed middle-lobe integral.
    x,w = windows(degree(n))
    return -20*n*n*fsum(a*b(t/40) for t,a in zip(x,w))


if __name__ == "__main__":
    for n in (1,2,3,4,10,100,1000,10**6,10**12):
        q = degree(n)
        x,w = windows(q)
        norm = fsum(map(abs,w))
        assert abs(norm-q)<1e-10
        assert all(abs(fsum(a*t**k for a,t in zip(w,x))-int(k==1))<1e-11
                   for k in range(1,q+1,2))
        bias = Q(n*n*q,2**(q+1)*(q+2))
        noise = 20*n*n*q*Q(1,50*n*n*q)
        assert bias < Q(1,16) and bias+noise < Q(1,2)
        print("capacity, windows, gain / N², bias",n,len(x),20*q,float(bias))
    assert abs(evaluate(lambda r:-2*r,1)-1)<1e-12
