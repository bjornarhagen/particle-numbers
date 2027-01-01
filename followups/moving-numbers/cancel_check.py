"""Check sign cancellation directly and the asymptotic cutoff scales separately."""
from math import exp, sqrt
import numpy as np


if __name__=="__main__":
    p,d,lam=64,.05,.5
    C=1+lam**2
    q,w=np.polynomial.legendre.leggauss(150)
    y=p*d*q*2/lam
    w=w/np.cosh(2*q)**p
    w/=w.sum()
    for xi in (.1,.8,1.2,2.):
        for eta in (-1.,.2,1.):
            target=np.exp(-.5*((1+C/p)*xi**2+d*d*eta**2))*(w@np.exp(1j*eta*y))
            for s in (-1,1):
                formal=np.exp(-.5*C*xi*xi/p)*(np.cosh(2*q)/np.cosh(2*q+1j*s*lam*xi/p))**p
                value=exp(-.5*(xi+s*d*eta)**2)*(w@(np.exp(1j*eta*y)*formal))
                assert abs(value-target)<1e-12
    print("formal cancellations",24)
    # Work in log sizes. A finite numerical example is far from the limiting regime.
    for logL in (10.,100.,10000.,1e8,1e12):
        ratio=32/sqrt(logL)
        bound=lam+5*sqrt(C*ratio)
        print("log log N, K/p, support certificate","%.2g"%logL,"%.4g"%ratio,round(bound,5))
    assert bound<1
