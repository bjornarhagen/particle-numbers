"""Conditional quadrature on a dense grid and deliberate cancellation of one mode."""
from math import pi
import numpy as np
from fixed_detector import source


if __name__=="__main__":
    for s in np.linspace(-.5,.5,201):
        c=np.cos(pi*s)
        prediction=np.exp(-.5*s)*(.5+c-c*c)
        _,d,n=source(np.array([s]),np.array([-2.]),np.ones(1),4.)
        assert abs(d-prediction)<1e-13 and abs(n-4*d)<1e-12
    s=np.array([-.5,.5])
    p=np.exp(.5*s)
    p/=p.sum()
    assert abs(p@np.exp((-.5+1j*pi)*s))<1e-14
    _,d,n=source(s,s,p,-1.)
    assert d>.38 and abs(n+d)<1e-12
    print("conditional checks",201,"one lost mode, combined gain",round(d,7))
    _,d,n=source(np.array([1.]),np.zeros(1),np.ones(1),2.)
    assert d<0 and abs(n-2*d)<1e-12
    print("outside calibrated range",round(d,7))
