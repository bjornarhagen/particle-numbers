"""Sharp direct noise on a uniform cloud, with guaranteed overlap retained."""
from fractions import Fraction as Q


def square(a,b,l,r):
    # Integral of (au+b)^2 over one segment.
    return a*a*(r**3-l**3)/3+a*b*(r*r-l*l)+b*b*(r-l)


if __name__=="__main__":
    for d in (Q(1),Q(1,2),Q(1,4),Q(1,10)):
        linear=square(3/d**3,0,Q(0),d)
        step=square(0,2/d**2,Q(0),d)
        tent=square(8/d**3,0,Q(0),d/2)+square(-8/d**3,8/d**2,d/2,d)
        assert (linear,step,tent)==(3/d**3,4/d**3,Q(16,3)/d**3)
        print("half width",d,"linear, sign, tent",linear,step,tent)
