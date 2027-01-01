"""Width witnesses for a skew two-point stock without a real frequency zero."""
import math
import numpy as np


def transform(values,weights,z,order=0):
    return weights@(np.exp(z*values)*values**order)


def binary(p):
    # Values before centering are 0 and 2 with probabilities p, 1-p.
    return np.array([0.,2.])-2*(1-p),np.array([p,1-p]),.5*complex(math.log(p/(1-p)),math.pi)


if __name__=="__main__":
    for p in (.1,.35,.7,.9):
        x,w,z=binary(p)
        assert abs(transform(x,w,z))<1e-14
        assert abs(transform(x,w,z,1))>.1
        for radius in (.1,.8,.999):
            s=radius*np.array([-1.,.35,1.])
            y=np.array([3.,-.7,-5.])
            q=np.array([.4,.2,.4])
            u=x[:,None]+s
            weights=w[:,None]*q
            v=y-2.25*u
            h=weights*np.exp(z*u)
            n=(v*h).sum()
            d=(u*h).sum()
            lower=abs(transform(x,w,z,1))*math.exp(-abs(z.real)*radius)*math.cos(z.imag*radius)
            assert abs(n/d+2.25)<1e-11 and abs(d)>=lower-1e-13
        a=x-(x.min()+x.max())/2
        assert abs(transform(a,w,z))<1e-14
        print("mass, root, denominator, boundary null",p,round(z.real,5),round(abs(d),5),
              round(abs(transform(a,w,z)),12))
