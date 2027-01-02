"""Reduce sample weight by using two different sets of allowed contacts."""
from itertools import product
from one_view import weight
from blind_comparison import A, B, I, mul, plus


def cheaper(x):
    y=mul(mul(A,x),A)
    return tuple(plus(v,I) for v in (mul(A,x),mul(B,x),plus(x,x),plus(y,y)))


def read(W,counters):
    p,q,r,s=counters
    if 4*p+7*q+r+s<4*W:
        return None
    i=W-p-2*q
    return i,p,r-2*i,s-2*i


if __name__=="__main__":
    for x in product(range(6),repeat=4):
        W=weight(x)
        samples=cheaper(x)
        assert sum(map(weight,samples))==7*W+4
        counts=tuple(t[0]-1+(t[2]//2 if h>=2 else 0) for h,t in enumerate(samples))
        assert read(W,counts)==x
        p,q,r,s=counts
        assert 4*p+7*q+r+s==4*W
    print("reduced sample weight checks",6**4)
