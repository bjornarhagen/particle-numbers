"""Midpoint rotation on the full instantaneous axis, with variable pulse delay."""
import numpy as np


def profile(x):
    t=np.clip(x,0,1)
    return 16*t*t*(1-t)**2


def trial(delay,n):
    t=(np.arange(2*n)+.5)/n
    a=profile(t)*15*np.pi/(32*n)
    b=profile(t-delay)*15*np.pi/(32*n)
    z=np.array([1.,0.,0.])
    for p,q in zip(a,b):
        rot=np.array([[0,-p,0],[p,0,-q],[0,q,0]])
        r=np.hypot(p,q)
        if r:
            z+=np.sinc(r/np.pi)*(rot@z)+.5*np.sinc(r/(2*np.pi))**2*(rot@(rot@z))
    ref=np.array([np.sqrt(.5),.5,.5])
    budget=(a*(np.cumsum(b)-b/2)).sum()
    return np.linalg.norm(z-ref),budget


if __name__=="__main__":
    for delay in (0,.125,.25,.5,.75,1):
        error,q=trial(delay,1024)
        assert error<=q+1e-11 and abs(error-trial(delay,512)[0])<1e-6
        print("delay %.3f deviation %.6g budget %.6g"%(delay,error,q))
