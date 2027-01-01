"""Reversible update of an existing scalar register on a nonzero domain."""
from fractions import Fraction as Q
from itertools import product


def gate(u,v,z,w):
    if w==0:
        raise ValueError("singular multiplier")
    return u/w,v*w,z-u*v/w,w


def undo(U,V,Z,W):
    return U*W,V/W,Z+U*V/W,W


if __name__=="__main__":
    count=0
    for a,b,c,d in product(range(-3,4),repeat=4):
        if not d:
            continue
        x=tuple(map(Q,(a,b,c,d)))
        out=gate(*x)
        assert undo(*out)==x
        assert out[1]==b*d and out[3]==d
        count+=1
    print("invertible tests",count)
    for n in (10,100,10000):
        assert gate(1,2,0,Q(1,n))[:3]==(n,Q(2,n),-2*n)
        print("scale",n,"hidden positions",n,-2*n)
    try:
        gate(1,2,0,0)
    except ValueError:
        print("singular zero rejected")
    else:
        raise AssertionError
