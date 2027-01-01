"""A polynomial that hides a change of gain on several smooth-profile calibrations."""
from fractions import Fraction as Q


def moment(j):
    # Normalized density 15/16 times (1-x^2)^2 on [-1,1].
    direct=Q(15,8)*(Q(1,2*j+1)-Q(2,2*j+3)+Q(1,2*j+5))
    assert direct==Q(15,(2*j+1)*(2*j+3)*(2*j+5))
    return direct


def trap(widths):
    p=[Q(1)]
    for a in widths:
        p=[x-a*a*y for x,y in zip([0]+p,p+[0])]
    return [t/moment(j) for j,t in enumerate(p)]


def read(coeffs,a):
    return 1+sum(t*a**(2*j)*moment(j) for j,t in enumerate(coeffs))


if __name__=="__main__":
    widths=[Q(1,4),Q(1,2),Q(3,4)]
    c=trap(widths)
    for r in widths:
        assert read(c,r)==1
    assert read(c,1)==1+Q(15,16)*Q(3,4)*Q(7,16)
    print("G minus one, even coefficients",c)
    print("calibrated gains",[read(c,r) for r in widths],"held out",read(c,1))
    for n in range(1,11):
        radii=[Q(i,n+1) for i in range(1,n+1)]
        p=trap(radii)
        assert all(read(p,r)==1 for r in radii)
        assert read(p,1)>1
    print("one through ten calibration profiles all fooled")
