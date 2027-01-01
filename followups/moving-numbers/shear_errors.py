"""Test spectral leakage and a failure outside the independence assumption."""
from math import cos,sin,pi,hypot
from shear_readers import direct, pulse


if __name__=="__main__":
    src=pulse(.5)
    for k in (pi,pi+.015,pi-.51,3*pi,2*pi):
        rho=hypot(sum(m*cos(k*x) for m,x,y in src),sum(m*sin(k*x) for m,x,y in src))
        worst=max(abs(direct(src,j*.001,7,k)-7) for j in range(2001))
        assert abs(worst-7*rho)<2e-12
        print("frequency, worst error at strength 7",round(k,5),round(worst,7))
    # V0=X mimics one extra shear at a=0.
    wrong=[(.5,-.5,-.5),(.5,.5,.5)]
    assert abs(direct(wrong,0,7,pi)-8)<1e-13
    print("tilted blank reads",round(direct(wrong,0,7,pi),8))
    # A single calibrated blank cannot be replaced by arbitrary centered shapes.
    for d in (.01,.001,.0001):
        assert abs(direct(pulse(d),0,7,pi))<40*d*d
