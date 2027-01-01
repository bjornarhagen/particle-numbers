"""Direct uniform-stock sensors and exact integration of clipped tents."""
from fractions import Fraction as Q
from itertools import product


def gain(d,slope,cap):
    peak=min(cap,slope*d/2)
    return d*peak*(d-peak/slope)/2


def segments(d,slope,cap):
    q=min(cap/slope,d/2)
    return [(Q(0),q,slope,0),(q,d-q,0,q*slope),(d-q,d,-slope,slope*d)]


def integrate(d,slope,cap,t,y,b):
    ans=0
    for l,r,a,c in segments(d,slope,cap):
        for sign in (-1,1):
            lo,hi=(l,r) if sign==1 else (-r,-l)
            x=max(lo,t-1)
            z=min(hi,t+1)
            if x<z:
                ans+=(b*a*(z**3-x**3)/3+(y*a+sign*b*c)*(z*z-x*x)/2+
                      sign*c*y*(z-x))/2
    return ans


if __name__=="__main__":
    count=0
    for r in [Q(1,10),Q(1,2),Q(3,4),Q(99,100)]:
        d=1-r
        for slope,cap in [(8/d**3,4/d**2),(9/d**3,3/d**2),(Q(25,2)/d**3,Q(5,2)/d**2)]:
            assert gain(d,slope,cap)==1
            for t,y,b in product((-r,0,r/2,r),(-7,0,3),(-2,0,5)):
                value=integrate(d,slope,cap,t,y,b)
                assert value==b
                count+=1
        print("radius, gain infimum, sharp slope",r,2/d**2,8/d**3)
    print("exact integrals",count)
