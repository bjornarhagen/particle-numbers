"""The spurious linear response of a Gaussian and the information in rare points."""
import math
import numpy as np


def population(shifts,heights,probs,b,k):
    phi=math.exp(-.5*k*k)
    trig=np.sin(k*shifts)
    den=phi*float(probs@(shifts*trig+k*np.cos(k*shifts)))
    num=b*den+phi*float(probs@(heights*trig))
    return den,num


if __name__=="__main__":
    s=np.array([-0.4,0.4])
    y=np.array([-1.,1.])
    p=np.array([.5,.5])
    for k in (.5,1.,2.,4.):
        d,n=population(s,y,p,0.,k)
        assert d!=0 and n!=0
        print("k, D, apparent b",k,round(d,8),round(n/d,6))
    rng=np.random.default_rng(247)
    for n in (64,1024,16384):
        u=rng.normal(size=(60,n))
        y=rng.choice([-1.,1.],size=u.shape)
        u+=.4*y
        v=y+3*u
        j=np.argmax(abs(u),axis=1)
        rows=np.arange(len(j))
        error=abs(v[rows,j]/u[rows,j]-3)
        assert np.allclose(error*abs(u[rows,j]),1)
        print("N, median extreme error",n,round(float(np.median(error)),5))
