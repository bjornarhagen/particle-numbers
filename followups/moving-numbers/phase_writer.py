"""Prepare two tagged oscillators using only an empty signal mode and passive mixing."""
from math import asin,cos,sin,sqrt,pi
from cmath import exp
from itertools import product


def mix(sign,angle,contamination=0j):
    gamma=100+sign
    beta=sign*asin(1/sqrt(2*gamma))
    y=exp(1j*angle)*sqrt(2*gamma-abs(contamination)**2)
    x=contamination
    a=cos(beta)*x+sin(beta)*y
    b=-sin(beta)*x+cos(beta)*y
    assert abs(abs(a)**2+abs(b)**2-2*gamma)<1e-10
    return a*b.conjugate()/abs(b)


if __name__=="__main__":
    for sign,j in product((-1,1),range(1024)):
        assert abs(mix(sign,j*pi/512)-sign)<1e-12
    print("arbitrary reference phases",2048)
    for residual in (.001,.01,.1):
        gain=sum(s*mix(s,0,s*residual).real/2 for s in (-1,1))
        assert abs(gain-1)>.99*residual
        print("occupied amplitude, gain",residual,round(gain,8))
