"""A real phase choice for an asymmetric smooth cloud with unknown correlated drift."""
from math import pi,cos
from cmath import phase
from itertools import product
import numpy as np


def stock(m=320):
    # X=.8 U+.2 W, U uniform on [-1,1], W a centered asymmetric smooth bump.
    # Center the bump before forming X so that E[X]=0.
    y,w=np.polynomial.legendre.leggauss(m)
    q=w*np.exp(-1/(1-y*y))*(1+.6*y)
    q/=q.sum()
    x=(.8*y[:,None]+.2*(y-q@y)[None,:]).ravel()
    p=(.5*w[:,None]*q[None,:]).ravel()
    return x,p


def calibration(x,p,k):
    e=np.exp(1j*k*x)
    return p@e,p@(x*e)


def observe(x,p,k,angle,layers,b):
    num=den=0.
    for mass,s,y in layers:
        u=x+s
        f=np.cos(k*u-angle)
        num+=mass*(p@(f*(y+b*u)))
        den+=mass*(p@(f*u))
    return num,den


if __name__=="__main__":
    x,p=stock(80)
    k=pi/.8
    z,c=calibration(x,p,k)
    assert abs(p@x)<1e-13 and abs(z)<1e-13
    print("real zero and phase",round(abs(z),11),round(abs(c),8),round(phase(c),8))
    worst=0.
    for b,r in product((-7,-.2,0,1,3.25),(.05,.2,.31,.39)):
        layers=[(.2,-r,4),(.8,r,-1)]
        n,d=observe(x,p,k,phase(c),layers,b)
        assert abs(d-abs(c)*cos(k*r))<1e-12
        worst=max(worst,abs(n/d-b))
    assert worst<1e-10
    print("20 correlated preparations, error below",1e-10)
    for r in (.39,.4,.41):
        n,d=observe(x,p,k,phase(c),[(1,r,5)],3)
        print("radius and two views",r,round(n,9),round(d,9))
