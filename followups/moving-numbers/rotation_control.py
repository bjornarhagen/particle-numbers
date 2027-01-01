"""Control with successive rotations, a changed input and a nonisometric register."""
from math import sin, cos, asin
from itertools import product
from fractions import Fraction as Q


def rotations(a,b):
    return (cos(a),sin(a)*cos(b),sin(a)*sin(b))


if __name__=="__main__":
    for k in [1,2,4,16,64]:
        err=0
        for i,j in product(range(-16,17),repeat=2):
            a,b=Q(i,16),Q(j,16)
            r=rotations(a/k,b/k)
            assert abs(sum(z*z for z in r)-1)<1e-14
            err=max(err,abs(k*k*r[2]-float(a*b)))
            assert abs(rotations(asin(a),asin(b))[2]-float(a*b))<1e-14
            m,u,v=Q(1),Q(0),Q(0)
            u+=a*m
            v+=b*u
            assert v==a*b and (m*m+u*u+v*v>1)==(a!=0)
        assert err<=1/(3*k*k)
        print("gain",k*k,"maximum sampled error %.7g"%err)
