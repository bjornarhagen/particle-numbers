"""Check the extremal multi-affine estimate at vertices and in closed form."""
from itertools import product
from math import pi, sqrt, prod
from fractions import Fraction as Q


def vertex(v):
    n=len(v)
    lhs=sum(prod((1+t)*Q(1,2) for t in v[:i])*prod(v[i+1:]) for i in range(n))
    rhs=n-Q(n-1,2)*(1-prod(v))
    if 0 in v:
        k=v.count(0)
        m=n-v[::-1].index(0)
        assert lhs==Q(2+n-m,2**k)
    assert lhs<=rhs


if __name__=="__main__":
    for n in range(1,11):
        for v in product((0,1),repeat=n):
            vertex(v)
    print("vertices verified",sum(2**i for i in range(1,11)))
    for n in (1,2,3,4,8,16,128,1024):
        c=2*sqrt(n)/pi
        if n>=3:
            assert 2*(n-1)/pi**2>.25
        print(n,"critical gain %.9g"%max(1,c))
