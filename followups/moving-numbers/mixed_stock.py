"""Finite harmonic estimator and the threshold at a duplicate uniform shift."""
import numpy as np
from math import pi, cos, exp
from fractions import Fraction


def floor_gain(R,sigma):
    m=int(1/(1-Fraction(str(R))))
    c=cos(pi*R)
    return m,exp(-.5*(pi*sigma*m)**2)*(c+cos(pi/(m+1)))/((1+abs(c))*pi*m*m)


def fit(u,v,R,sigma):
    k,f=floor_gain(R,sigma)
    probes=np.exp(1j*pi*np.outer(np.arange(1,k+1),u))
    d=probes@u/len(u)
    j=abs(d).argmax()
    if abs(d[j])<f/2:
        i=abs(u).argmax()
        return v[i]/u[i]
    return float(((probes[j]@v/len(u))/d[j]).real)


if __name__=="__main__":
    rng=np.random.default_rng(263)
    for R in (.25,.5,.75):
        sigma=.1
        k,f=floor_gain(R,sigma)
        print("R, probes, certified gain",R,k,round(f,7))
        for n in (256,4096):
            err=[]
            for trial in range(64):
                j=rng.integers(0,k,size=n)
                s=(2*j-(k-1))/k
                u=s+rng.uniform(-1.,1.,n)+sigma*rng.normal(size=n)
                y=np.where(s>=0,1.,-1.)
                b=3.
                v=b*u+y
                h=fit(u,v,R,sigma)
                err.append(abs(h-b))
                if trial==0:
                    assert abs(fit(u,v-20*u,R,sigma)-h+20)<1e-10
            print("N, mean absolute error",n,round(float(np.mean(err)),5))
