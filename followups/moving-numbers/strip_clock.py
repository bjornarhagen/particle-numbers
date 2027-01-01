"""Individual channel timing can fail on a smooth rising carrier."""
from fractions import Fraction as Q
from math import atan, pi


if __name__=="__main__":
    w=Q(1,51200)
    ratio=((1-w)/(1-2*w))**2/4
    err=400*w
    assert ratio<Q(251,1000) and err==Q(1,128)
    bound=(Q(251,1000)*Q(708,1000)+err)/(Q(707,1000)-err)
    assert Q(707,1000)**2<Q(1,2)<Q(708,1000)**2
    assert bound<Q(27,100) and (1+bound)**2<2
    print("mismatched scaled value at most %.7g"%float(4*atan(float(bound))/pi))
    for j in range(33):
        t=Q(j,32)
        assert -Q(16,3)*3*t*t*(1-t)**2*(1-2*t)==16*t*t*(1-t)**2*(2*t-1)
    print("asymmetric pulse integral checks",33)
