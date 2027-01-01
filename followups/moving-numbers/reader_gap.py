"""An exact family saturating a mixing bound for the dynamical reader."""
from fractions import Fraction as Q
from itertools import product
import numpy as np


def span(x):
    return max(x)-min(x)


def family(u):
    # Choose t=(1+u)/2, lambda=2+u, epsilon=u*t/(2*lambda).
    t=(1+u)/2
    lam=2+u
    eps=u*t/(2*lam)
    w=np.array([Q(1),t,t],dtype=object)
    T=np.full((3,3,3),eps,dtype=object)
    T[:,0]=T[0,:]=np.diag([Q(1)]*3)
    T[1,1,1]+=1
    T[2,2,2]+=1
    return T,w,lam,eps


def measure(T,w,lam):
    L=T.sum(axis=0).T
    assert np.array_equal(w@L,lam*w)
    P=(L.T*w)/(lam*w[:,None])
    assert all(sum(row)==1 for row in P)
    delta=min(sum(min(a,b) for a,b in zip(x,y)) for x,y in product(P,repeat=2))
    R=T[:,1,:].T
    f=(w@R)/w
    residual=(w@(R@L-L@R))/(lam*w)
    assert np.array_equal(residual,P@f-f)
    return delta,span(f),span(residual),abs(w@T[1,2]-w[1]*w[2])


if __name__=="__main__":
    for n in (4,16,256,65536):
        T,w,lam,eps=family(Q(1,n))
        delta,width,r,err=measure(T,w,lam)
        assert delta==1-2/lam and width==1 and r==delta
        assert err==w[1]/2
        print("u, epsilon, overlap, spread, mixed error",Q(1,n),eps,delta,width,err)
