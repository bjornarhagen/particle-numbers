"""Several explicit complex probes on a centered, exponentially tilted interval."""
import math
import numpy as np


def parameters(theta):
    return 1/math.tanh(theta)-1/theta,2*math.sinh(theta)/theta


def number(R):
    from fractions import Fraction
    return int(1/(1-Fraction(str(R))))+1


def measure(theta,s,y,p,b,n):
    m,Z=parameters(theta)
    j=np.arange(1,n)
    z=-theta+1j*np.pi*j
    derivative=np.exp(-m*z)*2*(-1.)**j/(Z*1j*np.pi*j)
    den=derivative*(np.exp(z[:,None]*s)@p)
    x,w=np.polynomial.legendre.leggauss(90)
    weight=(w*np.exp(theta*x)/Z)[:,None]*p
    u=x[:,None]-m+s
    v=y+b*u
    obs=np.array([(weight*v*np.exp(a*u)).sum() for a in z])
    return den,obs


if __name__=="__main__":
    theta=.5
    s=np.array([-.5,.5])
    p=np.exp(theta*s)
    p/=p.sum()
    d,n=measure(theta,s,np.array([1.,-1.]),p,-3.,number(.5))
    assert abs(d[0])<1e-14 and abs(d[1])>.1
    assert abs(n[1]/d[1]+3)<1e-12
    print("first two gains",np.abs(d[:2]).round(7))
    for R in (.5,.75,.9,.99):
        print("R, sufficient positive frequencies",R,number(R)-1)
