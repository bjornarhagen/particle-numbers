"""Independent formal series calculation and spectral reconstruction."""
from math import factorial
from fractions import Fraction as Q
import numpy as np
from moment_matrix import moments


def times(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(len(a))]


def expansion(p,t,K):
    # Multiply the proposed series by (cosh(z/2p)+t*sinh(z/2p))**p.
    f=[Q(1,2*p)**j*(1 if j%2==0 else t)/factorial(j) for j in range(2*K+2)]
    out=[z/factorial(j) for j,z in enumerate(moments(p,t,K))]
    while p:
        if p%2:
            out=times(out,f)
        p//=2
        f=times(f,f)
    return out


if __name__=="__main__":
    K=5
    for p in (64,256,512):
        for t in (Q(0),Q(1,3),Q(-1,2)):
            series=expansion(p,t,K)
            assert all(v==(Q(5,8*p)**(i//2)/factorial(i//2) if i%2==0 else 0)
                       for i,v in enumerate(series))
            m=np.array(moments(p,t,K),dtype=float)
            ix=np.add.outer(np.arange(K+1),np.arange(K+1))
            a=np.linalg.inv(np.linalg.cholesky(m[ix]))
            J=a@m[ix+1]@a.T
            x,V=np.linalg.eigh((J+J.T)/2)
            w=V[0]**2
            assert max(abs(x))<1 and min(w)>0
            assert max(abs((x**j)@w-u) for j,u in enumerate(m))<1e-10
    print("exponential identities and spectral measures",9,"moments per law",len(m))
