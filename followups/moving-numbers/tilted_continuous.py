"""Choose a continuous central interpolation and compare two biased inputs."""
import numpy as np
from tilted_probes import parameters


if __name__=="__main__":
    t=.5
    R=.7
    m,Z=parameters(t)
    d=1-R
    A=t*Z/2
    x,w=np.polynomial.legendre.leggauss(50)
    def integral(f,a,b):
        return w@f(a+(1+x)*(b-a)/2)*(b-a)/2
    left=A*np.exp(t*R)
    right=A*np.exp(-t*R)
    def base(y):
        return np.where(abs(y)<=d,left+(right-left)*(1+y/d)/2,A*np.exp(t*(y-np.sign(y))))
    def split(f,s):
        return integral(f,s-1,-d)+integral(f,-d,d)+integral(f,d,s+1)
    a=-split(base,0)*3/(4*d)
    b=(Z-split(lambda y:y*base(y),0))*15/(4*d**3)
    def gain(y):
        return base(y)+(a+b*y)*np.maximum(0.,1-(y/d)**2)
    for s in np.linspace(-R,R,41):
        for slope,height in ((-3.,2.),(0.,-5.)):
            value=split(lambda y:(height+slope*(y-m))*gain(y),s)*np.exp(-t*s)/Z
            assert abs(value-slope)<1e-11
    print("continuous direct checks",82)
    print("endpoint jumps",abs(gain(-d)-left),abs(gain(d)-right))
