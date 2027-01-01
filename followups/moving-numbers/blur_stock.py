"""Independent blur and a correlated displacement with the same marginal law."""
import math
import numpy as np


def sine_gain(width,radius):
    return math.exp(-.5*(math.pi*width)**2)*math.cos(math.pi*radius)/math.pi


def truncated_direct(width,d):
    # b=1, S=Y=0. Integrate the old uniform reader after Gaussian blur.
    x,w=np.polynomial.legendre.leggauss(100)
    if width==0:
        return 1.
    a=math.sqrt(2)*width
    cdf=lambda t:math.erf(t/a)
    p=np.array([(cdf(u+1)-cdf(u-1))/4 for u in d*x])
    return 3*float(w@(x*x*p))


if __name__=="__main__":
    for width in (0.,.1,.25,.5,1.):
        val=truncated_direct(width,.8)
        print("width, D, old direct response",width,round(sine_gain(width,.2),7),round(val,7))
        assert val<=1+1e-12
    x,w=np.polynomial.legendre.leggauss(120)
    for blur in (-x/2,x/2):
        u=x+blur
        d=w@(u*np.sin(np.pi*u))
        n=w@(x*np.sin(np.pi*u))
        print("same displacement law, apparent input",round(n/d,7))
        assert abs(n/d-(2 if blur[0]>0 else 2/3))<1e-12
