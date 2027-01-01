"""Scaled-input alternatives and the bounded-interval arithmetic tests."""
from fractions import Fraction as Q
from itertools import product


def worst(F,labels,H,points):
    add=mul=gap=Q(0)
    for d,e in product(labels,repeat=2):
        h=H(d,e)
        for x in points:
            a=F(x,d)
            gap=max(gap,abs(a-x))
            for y in points:
                b=F(y,e)
                if abs(x+y)<=1:
                    add=max(add,abs(F(x+y,h)-a-b))
                mul=max(mul,abs(F(x*y,h)-a*b))
    return add,mul,gap


if __name__=="__main__":
    scales=(Q(1),Q(3,4),Q(1,2))
    xs=[Q(j,8) for j in range(-8,9)]
    eps=Q(1,100)
    for H in (lambda d,e:d,lambda d,e:Q(1),lambda d,e:min(d,e)):
        assert worst(lambda x,d:x,scales,H,xs)==(0,0,0)
        f=lambda x,d:x+(eps/4 if d<1 else 0)
        a,b,g=worst(f,scales,H,xs)
        assert g==eps/4 and max(a,b)<=eps
        print("perturbed defects and distance",a,b,g)
    raw=worst(lambda x,d:d*x,scales,min,xs)
    assert max(raw[:2])>eps
    print("numerator alone",*raw)
