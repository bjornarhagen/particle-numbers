"""Check the longitudinal curvature on commuting and noncommuting contacts."""
from fractions import Fraction as Q
from itertools import product


def poisson(z,w):
    return sum(a*d-b*c for (a,b),(c,d) in zip(z,w))


if __name__=="__main__":
    for a,b,u,v in product(range(-3,4),repeat=4):
        # Three internal pairs: first driver, second driver and receiver.
        across=[(0,v),(0,0),(0,a)]
        shear=[(0,0),(0,-Q(u*u,2)),(-u*b,0)]
        second=[(0,-Q(u*u,2)),(0,0),(-u*a,0)]
        assert poisson(across,shear)==a*b*u
        assert poisson(shear,second)==0
        assert poisson(shear,across)==-a*b*u
    print("2401 curvature signs and commuting-force tests")
    k=Q(35,16)
    assert k*(1-1+Q(3,5)-Q(1,7))==1
    # At an aligned incompatible encounter both rates are +2.
    force=[2*k*k,-2*k*k,0]
    assert sum(force)==0 and force[0]==Q(1225,128)
    print("extra accelerations",force)
