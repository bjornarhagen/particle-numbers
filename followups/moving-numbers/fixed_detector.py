"""One fixed detector shape, with a first-frequency failure built into the tests."""
import numpy as np
from math import pi
from tilted_probes import parameters
from local_divider import drive


def weight(u):
    m,Z=parameters(.5)
    out=np.zeros_like(u)
    for j,c in ((1,1.),(2,-.5)):
        z=-.5+1j*pi*j
        derivative=np.exp(-m*z)*2*(-1)**j/(Z*1j*pi*j)
        out+=c*(np.exp(z*u)/derivative).real
    return out


def source(s,y,p,b):
    x,w=np.polynomial.legendre.leggauss(64)
    m,Z=parameters(.5)
    mass=(w*np.exp(.5*x)/Z)[:,None]*p
    u=x[:,None]-m+s
    v=y+b*u
    f=weight(u)
    return float((mass*v).sum()),float((mass*u*f).sum()),float((mass*v*f).sum())


if __name__=="__main__":
    rng=np.random.default_rng(271)
    for b in (-3.,0.,.8,7.):
        s=np.array([-.5,.5])
        p=np.ones(2)/2
        ordinary,D,N=source(s,2*s,p,b)
        assert abs(ordinary)<1e-12 and D>=.5*np.exp(-.25)
        probe=drive((0.,0.,D,N,0.),5*pi,6000)[-1]
        assert abs(probe-b)<1e-6
        print("slope, ordinary, launch, turn",b,round(ordinary,8),round(D,7),round(probe,6))
    for j in range(48):
        s=rng.uniform(-.5,.5,12)
        p=rng.exponential(size=12)
        p/=p.sum()
        y=3*s**2+rng.normal(size=12)
        b=rng.uniform(-7,7)
        _,D,N=source(s,y,p,b)
        assert D>=.5*np.exp(-.25) and abs(N-D*b)<1e-11
        assert abs(drive((0.,0.,D,N,0.),5*pi,5000)[-1]-b)<2e-6
    print("extra correlated laws through the same device",48)
