"""Find a near collision of finite waves at one averaging port, with refinement."""
import numpy as np
from numpy.polynomial import Chebyshev, chebyshev
from integral import pulse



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
    return blocks([0,.1,.3,.4,.6,.7,.9,1]),blocks([0,1,2,3,4])



def solve(ops,a,b,c,width):
    (s,I,Ds,X),(y,J,Dy,Y) = ops
    t=10*np.minimum(s,1-s)
    def smooth(v):
        r=np.clip(v,0,1)
        return r*r*(3-2*r)
    f=(-.5*smooth(t)+1.5*smooth(t-3))[:,None]
    g=pulse(.5-np.clip(y,0,1),(a,0,0),1)[None,:]
    h=pulse(np.clip(y-2,0,1)-.5,(b,c,0),1)[None,:]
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
    def point(u):
        return X(u)@p@Y(4-u)
    t,w=np.polynomial.legendre.leggauss(24)
    return sum(point(.5+width*u)*r/2 for u,r in zip(t,w)),point(.5)


if __name__=="__main__":
    for degree in (10,14,18,22):
        ops=panel(degree)
        a,c=.25,.25
        def reading(b):
            return solve(ops,a,b,c,.1)
        assert reading(-2e-6)[0]<0<reading(-.5e-6)[0]
        y0,_=reading(0)
        y1,_=reading(1e-5)
        b=-y0/(y1-y0)*1e-5
        v,point=reading(b)
        assert abs(v)<1e-17 and point < -1e-11 and -1e-6<b<-9e-7
        print("degree, b, area product, average, point",degree,*(f"{t:.9g}" for t in
              (b,4*a*b/225,v,point)))
