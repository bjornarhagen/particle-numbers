"""Finite conditional quadrature. Check the cancellation of the observed characteristic functions."""
from fractions import Fraction as Q
import numpy as np
from moment_matrix import moments


def rule(q,p,K):
    t=Q(float(np.tanh(q))).limit_denominator(10**9)
    m=np.array(moments(p,t,K),dtype=float)
    a=np.add.outer(np.arange(K+1),np.arange(K+1))
    b=np.linalg.inv(np.linalg.cholesky(m[a]))
    j=b@m[a+1]@b.T
    x,v=np.linalg.eigh((j+j.T)/2)
    return x,v[0]**2


def experiments(p=64,K=4,d=.05):
    lam=.5
    q,w=np.polynomial.legendre.leggauss(100)
    q=2*q
    w=w/np.cosh(q)**p
    w=w/w.sum()
    y=p*d*q/lam
    x,v=map(np.array,zip(*(rule(a,p,K) for a in q)))
    assert np.max(abs(x))<1 and min(v.flat)>0
    return y,w,x,v


def characteristic(y,w,x,v,sign,xi,eta,d=.05,sd=.1,scale=1.):
    g=np.exp(-.5*((xi+sign*d*eta)**2+(sd*eta)**2))
    shift=np.sum(v*np.exp(1j*sign*scale*xi*x),axis=1)
    return g*(w@(shift*np.exp(1j*eta*y)))


if __name__=="__main__":
    for K in (1,2,4):
        data=experiments(K=K)
        gaps=[]
        missed=[]
        for xi in (.2,.8,1.5,2.):
            for eta in (-1.,.5,1.):
                for scale,values in ((1.,gaps),(0.,missed)):
                    f=[characteristic(*data,s,xi,eta,scale=scale) for s in (-1,1)]
                    values.append(abs(f[1]-f[0]))
        print("order, max gap, omit correction",K,"%.3g"%max(gaps),"%.3g"%max(missed))
        assert max(missed)>.01 and max(gaps)<(.001 if K==1 else .00001)
