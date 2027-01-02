"""Responses of two dimensionless real symmetric matrices."""
from fractions import Fraction as F


def h(u,b):
    return u+b*u*u*(1-u)


def gap2(u,b):
    return 4*(1+h(u,b)**2)


if __name__=="__main__":
    a,z = F(7,10),F(4,5)
    for b in (0,2):
        assert (h(0,b),h(1,b))==(0,1)
        slope = 8*h(1,b)*(1-b)
        assert slope==(8 if b==0 else -8)
        print("beta, squared gap at one, derivative",b,gap2(1,b),slope)
    assert 1+4*z-6*z*z>0
    assert h(a,2)==F(497,500)
    assert gap2(z,0)<F(13,5)**2
    assert gap2(a,2)>F(14,5)**2
    print("decision threshold",F(27,10))
