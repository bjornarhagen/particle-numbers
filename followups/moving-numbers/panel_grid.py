"""Independent propagation with panel boundaries at the carrier joins."""
import numpy as np
from numpy.polynomial import Chebyshev, chebyshev
from fractions import Fraction as Q
from plateau import shape, points, rows


def panel(n):
    s = (1-np.cos(np.pi*np.arange(n+1)/n))/2
    polys = [Chebyshev.basis(i,domain=[0,1]) for i in range(n+1)]
    T = np.linalg.inv(chebyshev.chebvander(2*s-1,n))
    P = np.array([q.integ(lbnd=0)(s) for q in polys]).T @ T
    D = np.array([q.deriv()(s) for q in polys]).T @ T
    def blocks(edges):
        width = np.diff(edges)
        x = np.concatenate([l+s*h for l,h in zip(edges,width)])
        I = (np.kron(np.diag(width),P)+
             np.kron(np.tril(np.ones((4,4)),-1)*width[None,:],np.tile(P[-1],(n+1,1))))
        deriv = np.kron(np.diag(1/width),D)
        def sample(t):
            out = np.zeros_like(x)
            j = min(3,np.searchsorted(edges[1:],t))
            u = (t-edges[j])/width[j]
            out[j*(n+1):(j+1)*(n+1)] = chebyshev.chebvander(2*u-1,n)[0] @ T
            return out
        return x,I,deriv,sample
    return blocks([0,1/16,13/16,14/16,1]),blocks([0,1,2,3,4])


def solve(n,den,width):
    (s,I,Ds,X),(y,J,Dy,Y) = panel(n)
    f = np.array([float(shape(q)) for q in s])[:,None]
    def bump(q):
        a = np.clip(q,0,1)
        return (4*a*(1-a))**2/4
    g,h = bump(y)[None,:],bump(y-2)[None,:]
    P = lambda u:I@u@J.T
    B = lambda u:2*u+I@u@Dy.T+Ds@u@J.T
    R = lambda u:I@u-u@J.T
    lam = 1/(16*den**2)
    U = W = np.zeros((len(s),len(y)))
    v,z = g,h
    for _ in range(10):
        q = f-lam*B(U*v)
        b = R(q*v)-lam*B(W*z)
        H = z*b
        U,W,v,z = P(v*q)-lam*R(W*z),P(H),g+lam*P(U*q),h+lam**2*P(W*b)
    p = -lam*(I@H+H@J.T)
    z,w = np.polynomial.legendre.leggauss(12)
    def measure(x):
        return sum((X(x+width*a)@p@Y(4-x-width*a))*v/2 for a,v in zip(z,w))
    values = np.array([measure(float(t)) for t in points])
    return np.array(rows(Q(1,den)),float) @ values


if __name__=="__main__":
    for n in (12,18):
        for width in (0,1/32,1/16):
            val = solve(n,32,width)
            print("degree, width, readings",n,width,*(f"{z:.6f}" for z in val))
            if width==0:
                assert abs(val[2])<.01
            if width==1/16:
                assert -.52<val[2]<-.5
