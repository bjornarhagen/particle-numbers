"""Full density comparison after independent smooth vertical displacement."""
from math import exp,sqrt,pi


def density(x):
    return exp(-x*x/2)/sqrt(2*pi)


def variation(b):
    # At the two interior horizontal bins the signed differences have opposite laws.
    # The two end bins have identical vertical laws for both models.
    h=.002
    total=0.
    for j in range(-4500,4501):
        y=h*j
        diff=2*(density(y-b)-density(y+b))+density(y+2*b)-density(y-2*b)
        total+=abs(diff)/8
    return h*total


if __name__=="__main__":
    for j in (4,8,16,32,64):
        b=1/j
        tv=variation(b)
        assert .2*b**3<tv<3*b**3
        print("Gaussian displacement",j,"variation / b^3",round(tv/b**3,7))
