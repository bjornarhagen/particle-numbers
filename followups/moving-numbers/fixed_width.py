"""Equal width and equal count, varying the internal profile."""
from math import pi,cos,sin,sqrt
import numpy as np


def profiles(order):
    y,w=np.polynomial.legendre.leggauss(order)
    yield "endpoints",np.array([-1.,1.]),np.array([.5,.5]),pi/2
    yield "circle",np.cos((y+1)*pi/2),.5*w,None
    yield "uniform",y,.5*w,pi
    q=w*np.exp(-1/(1-y*y))
    q/=q.sum()
    yield "smooth",(.8*y[:,None]+.2*y[None,:]).ravel(),(.5*w[:,None]*q[None,:]).ravel(),pi/.8
    yield "raised",y,.5*w*(1+np.cos(pi*y)),2*pi


def inspect(name,x,p,k,r=.2):
    if k is None:
        lo,hi=2.,3.
        for _ in range(60):
            a=(lo+hi)/2
            if p@np.cos(a*x)>0: lo=a
            else: hi=a
        k=(lo+hi)/2
    assert abs(p@np.cos(k*x))+abs(p@np.sin(k*x))<1e-10
    u=x+r
    f=np.sin(k*u)
    den=p@(f*u)
    assert den>0 and abs(p@(x*np.sin(k*x))*cos(k*r)-den)<1e-10
    noise=sqrt(p@(f**2))/den
    return k,pi/(2*k),p@(x*x),den,noise


if __name__=="__main__":
    for row in profiles(96):
        print(row[0],*(round(t,6) for t in inspect(*row)))
    for a,b in zip(profiles(72),profiles(120)):
        assert max(abs(q-z) for q,z in zip(inspect(*a),inspect(*b)))<1e-9
