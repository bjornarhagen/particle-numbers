"""Every stage of the two-heavy example, and a collector that always has a match."""
from fractions import Fraction as F
from rare_control import laplace


def clock(rate,s):
    return rate/(rate+s)


def regular(h,r):
    # The second rate is an additional parallel path to the same valid contact.
    return sum(F(1,j)/(1+r) for j in range(1,h+1))


if __name__=="__main__":
    for r in (F(1,10000),F(1,3),F(1)):
        for s in (F(1),r,F(1,10)):
            right=clock(1+r,s)*(clock(1,s)+r*clock(r,s))/(1+r)
            wrong=clock(2*r,s)*clock(1,s)
            assert laplace(2,1,r,s)==clock(2+r,s)*(2*right+r*wrong)/(2+r)
        assert regular(20,r)*(1+r)==regular(20,F(0))
    print("two-heavy transforms and parallel rates checked")
