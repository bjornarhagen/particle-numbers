"""Evolve the untruncated field on three carrier cells and four multiplier slots."""
import numpy as np
from numpy.polynomial import Chebyshev, chebyshev
from integral import pulse
from median_view import three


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
             np.kron(np.tril(np.ones((len(width),len(width))),-1)*width[None,:],np.tile(P[-1],(n+1,1))))
        deriv = np.kron(np.diag(1/width),D)
        def sample(t):
            out = np.zeros_like(x)
            j = min(len(width)-1,np.searchsorted(edges[1:],t))
            u = (t-edges[j])/width[j]
            out[j*(n+1):(j+1)*(n+1)] = chebyshev.chebvander(2*u-1,n)[0] @ T
            return out
        return x,I,deriv,sample
    return blocks([0,1/3,2/3,1]),blocks([0,1,2,3,4])


def solve(ops,row,a,b,N,offset=0,width=0):
    (s,I,Ds,X),(y,J,Dy,Y) = ops
    f=0
    for j,h in enumerate(row):
        t=np.clip(3*s-j,0,1)
        f=f+float(h)*(4*t*(1-t))**2*(1-7*(2*t-1)**2)
    f=f[:,None]
    g=pulse(.5-np.clip(y,0,1),a,N)[None,:]/(24*N)
    h=pulse(np.clip(y-2,0,1)-.5,b,N)[None,:]/(24*N)
    P = lambda u:I@u@J.T
    B = lambda u:2*u+I@u@Dy.T+Ds@u@J.T
    R = lambda u:I@u-u@J.T
    lam=1/64
    U=W=np.zeros((len(s),len(y)))
    v,z=g,h
    for _ in range(10):
        q=f-lam*B(U*v)
        first=R(q*v)-lam*B(W*z)
        H=z*first
        U,W,v,z=P(v*q)-lam*R(W*z),P(H),g+lam*P(U*q),h+lam**2*P(W*first)
    p=-lam*(I@H+H@J.T)
    def point(x):
        return X(x)@p@Y(4-x)
    t,w=np.polynomial.legendre.leggauss(12) if width else ([0],[2])
    def average(x):
        return sum(point(x+offset+width*u)*r/2 for u,r in zip(t,w))
    return np.array([average((2*j+1)/6) for j in range(3)])*2073600*N**4*[1,2,2]


if __name__=="__main__":
    cases=[((1,-1,1),(-1,1,-1)),((0,1,1),(0,1,0)),
           ((4,-3,1),(-4,4,4)),((19,15,20),(20,-18,3))]
    for degree in (10,16,22):
        ops=panel(degree)
        errors=[]
        for row in three:
            for a,b in cases:
                n=max(map(abs,a+b))
                h=1/(90*n)
                for offset,width in [(0,0),(h,0),(-h,0),(h/3,h/2)]:
                    y=solve(ops,row,a,b,n,offset,width)
                    error=abs(np.median(y)-a[0]*b[0])
                    assert error<.48
                    errors.append(error)
        print("degree,cases,worst median discrepancy",degree,len(errors),f"{max(errors):.6g}")
    y=solve(ops,three[0],(3,0,0),(3,0,0),3,1/30)
    print("too far from centers",*(f"{z:.6g}" for z in y))
    assert round(np.median(y))!=9
