"""Crossings can move while height and slope over the observed interval stay fixed."""
from fractions import Fraction as Q
from math import comb


def primitive(s,c):
    # Unit interval before observed [0,1], variable integrated area at s=0.
    # t=s+1 on [-1,0]. f=3t²-2t³ minus a smooth bump.
    t=s+1
    return t**3-Q(1,2)*t**4-(c+Q(1,2))*(10*t**3-15*t**4+6*t**5)


if __name__=="__main__":
    for j in range(1,16):
        c=Q(j,16)
        assert primitive(-1,c)==0 and primitive(0,c)==-c
        assert primitive(0,c)+c==0
    print("15 changes to the past, same observed carrier")
    # For f=1, missing first powers are uniform limits of higher odd powers.
    for n in (1,4,16,64,256):
        # Maximum on [-1,1] of |z|(1-z²)^n at z²=1/(2n+1).
        square=Q(1,2*n+1)*(1-Q(1,2*n+1))**(2*n)
        assert square<=Q(1,2*n+1)
        z=Q(1,2)
        assert z-sum((-1)**(j+1)*comb(n,j)*z**(2*j+1) for j in range(1,n+1))==z*(1-z*z)**n
        print("degree",2*n+1,"max missing-power error %.6g"%float(square)**.5)
