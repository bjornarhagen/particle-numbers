"""Rational bounds for the nonlinear strip, normalized by leading height H."""
from fractions import Fraction as Q
from math import isqrt


def constants():
    # Use delta <= 3, w <= L*w <= 1/1000, H <= 1.
    d=3
    w=lw=Q(1,1000)
    r,s,u=2,1,4
    vdiff=2*d*u*(r+s)*lw  # |v-g|/w
    v=1+vdiff*w
    vt=4+d*u*(r+s)*(2*lw+w*w)
    unew=r+2*d*v*u*w
    snew=d*(2*v*(r+s)+u*w*vt)  # norm S / (H*w)
    assert v<Q(1001,1000) and vt<5 and unew<u and snew<19
    err=2*d*(2*vdiff*r+2*v*19+u*5)  # norm of R minus f times rotation / (H*L*w)
    p=err+19
    assert p<400 and 1+w*err<r and w*snew<s
    return vdiff,v,vt,unew,snew,err,p


def margin(n,cap,smooth):
    # Use an integer upper bound on max(1,sqrt(n/2)).
    g=isqrt((n-1)//2)+1
    assert 2*g*g>=n
    scale=g*cap**n
    ratio=4 if smooth else 1
    w=Q(1,6400*ratio*n*scale)
    height=64*w*w*(1-2*w)**2 if smooth else 1
    noise=height/(16*ratio*scale)
    error=2*g*ratio*(400*n*w+noise/height)*cap**n
    assert error==Q(1,4) and n*w<Q(1,1000)
    return w,noise


if __name__=="__main__":
    print("strip constants",*[float(c) for c in constants()])
    for n in (1,2,4,8,16):
        for cap in (1,2,10):
            for smooth in (False,True):
                w,noise=margin(n,cap,smooth)
                print(n,cap,"smooth" if smooth else "jump","w %.5g noise %.5g"%(w,noise))
