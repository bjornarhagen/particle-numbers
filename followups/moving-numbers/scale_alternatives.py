"""Exact grid tests and changes of multiplier, normalization and arity."""
from fractions import Fraction as Q


if __name__=="__main__":
    for j in range(1,500):
        d=Q(j,500)
        f=d*d*(2-d*d)
        assert f-d==d*(1-d)*(d*d+d-1)
        assert (f>=d)==(d*d+d>=1)
    # Allowing an unnormalized quadratic changes the threshold.
    for d in (Q(3,10),Q(1,2),Q(2,3)):
        c=2/(1+d*d)
        lo=c*d*d*(2-c*d*d)
        hi=c*(2-c)
        assert lo==hi and lo>=d
        print("lower scale, corrected minimum, coefficient",d,lo,c)
    # Three factors arrive before a single correction.
    d=Q(7,10)
    assert d*d*(2-d*d)>d and d**3*(2-d**3)<d
    print("same correction, opposite drift with 2 and 3 factors")
