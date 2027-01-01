"""Score moment bounds by independent integration and a translation test."""
from math import exp, cosh, sqrt, pi
import numpy as np
from tail_reading import estimate


if __name__=="__main__":
    x,w=np.polynomial.hermite.hermgauss(90)
    count=0
    for s in np.linspace(-1,1,7):
        u=x*sqrt(2)+s
        for y in (-1,-.2,1):
            for a in (1.01,1.6,2.):
                for sign in (-1,1):
                    t=3.5
                    A=t*y+sign*a*s
                    g=u*np.sinh(t*y+sign*a*u)
                    m=sign*(w@g)/sqrt(pi)
                    low=exp(.5*a*a)*(a-1)*cosh(A)
                    high=exp(2*a*a+t+a)*(1+(1+2*a)**2)*cosh(A)
                    assert m>=low*(1-1e-12) and (w@(g*g))/sqrt(pi)<=high*(1+1e-12)
                    count+=1
    print("conditional bounds",count)
    u=np.array([-2.,1.,3.])
    v=np.array([-1.,.75,1.])
    for t in (.01,1,100,1500):
        assert abs(estimate(u,v+37*u,t,1)-estimate(u,v,t,1)-37)<1e-11
    print("translation tests including large exponents",4)
