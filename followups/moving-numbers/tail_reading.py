"""A convex Gaussian slope estimator with a stable score evaluation."""
from math import log, exp
import numpy as np


def estimate(u,v,t,M):
    j=int(abs(u).argmax())
    assert u[j]!=0 and t>0
    radius=(2*M+log(2*len(u))/t)/abs(u[j])
    center=v[j]/u[j]
    lo=center-radius
    hi=center+radius
    for step in range(64):
        x=(lo+hi)/2
        z=t*(v-x*u)
        a=abs(z).max()
        score=u@(np.exp(z-a)-np.exp(-z-a))
        if score>=0:
            lo=x
        else:
            hi=x
    return (lo+hi)/2


def fail_bound(N,R,M,t,a):
    assert a>R and M>0
    return min(1.,2*exp(a*a+a*R+t*M-log(N))*(1+(R+2*a)**2)/(a-R)**2)


if __name__=="__main__":
    rng=np.random.default_rng(249)
    N=2048
    b=-2.5
    for mode in ("locked","sparse","independent"):
        errors=[]
        for rep in range(64):
            s=rng.choice([-1.,1.],N)
            y=s.copy()
            if mode=="sparse":
                y*=rng.random(N)<.002
            if mode=="independent":
                y=rng.choice([-1.,1.],N)
            u=rng.normal(size=N)+s
            v=y+b*u
            h=estimate(u,v,log(N)/2,1.)
            j=int(abs(u).argmax())
            errors.append([abs(h-b),abs((u@v)/(u@u)-b),abs(v[j]/u[j]-b)])
        print(mode,"cosh, fitted line, extreme",np.mean(errors,axis=0).round(5))
    for k in (12,30,100):
        N=10**k
        L=log(N)
        t=L-6*log(L)
        a=1+1/L
        print("10^",k,"radius, failure bound",round(a/t,6),round(fail_bound(N,1,1,t,a),8))
