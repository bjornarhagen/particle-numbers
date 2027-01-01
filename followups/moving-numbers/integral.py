"""Solve the two-encounter null-coordinate integral equations by iteration."""
import numpy as np
from numpy.polynomial import Chebyshev, chebyshev
from fractions import Fraction as Q
from triples import nodes, reader, target


def operators(n):
    # Chebyshev endpoints, one local polynomial per unit interval.
    x = (1-np.cos(np.pi*np.arange(n+1)/n))/2
    T = [Chebyshev.basis(i,domain=[0,1]) for i in range(n+1)]
    inv = np.linalg.inv(chebyshev.chebvander(2*x-1,n))
    def evaluate(func):
        return np.array([func(t) for t in T]).T @ inv
    P = evaluate(lambda t:t.integ(lbnd=0)(x))
    D = evaluate(lambda t:t.deriv()(x))
    c = np.array(nodes,float)
    out = evaluate(lambda t:t(c))
    return x,P,D,out


def pulse(u,a,n):
    return (1-4*u*u)**2*(a[0]+2*a[1]*u+(3*a[2]/14)*(28*u*u-1))/(4*n)


def evolve(a,b,n,den,ops,iterations=10):
    s,P,D,out = ops
    lam = (1/(4*den))**2
    f = (4*s*(1-s))**2
    t = np.zeros_like(s)
    g = np.concatenate((pulse(.5-s,a,n),t,t,t))[None,:]
    h = np.concatenate((t,t,pulse(s-.5,b,n),t))[None,:]

    def S(z):
        return P @ z

    def Y(z):
        v = z.reshape(len(s),4,-1) @ P.T
        v[:,1:,:] += np.cumsum(v[:,:-1,-1],axis=1)[:,:,None]
        return v.reshape(len(s),-1)

    def B(z):
        dy = (z.reshape(len(s),4,-1) @ D.T).reshape(len(s),-1)
        return 2*z + S(dy) + Y(D @ z)

    zero = np.zeros((len(s),4*len(s)))
    U,W,v,w = zero,zero,g,h
    last = None
    for _ in range(iterations):
        q = f[:,None]-lam*B(U*v)
        first = v*q
        Q1 = S(first)-Y(first)-lam*B(W*w)
        second = w*Q1
        U,W,v,w = (S(Y(first))+lam*(Y(W*w)-S(W*w)),
                   S(Y(second)), g+lam*S(Y(U*q)), h+lam**2*S(Y(W*Q1)))
        p = -lam*(S(second)+Y(second))
        # At t=2, y=4-s lands on the last interval in reverse order.
        value = np.diag(out @ p[:,-len(s):][:,::-1] @ out.T)
        if last is not None:
            change = np.max(abs(last-value))
        last = value
    return value,change


def reading(a,b,n,den,ops):
    p,change = evolve(a,b,n,den,ops)
    weighted = np.array(reader(Q(1,den),n),float) @ p
    return weighted, change


if __name__ == "__main__":
    for degree in (12,18,26):
        ops = operators(degree)
        for a,b in [((2,-1,0),(3,4,0)),((0,1,0),(0,-1,0)),((1,1,1),(1,-1,1))]:
            n = max(map(abs,a+b))
            value,change = reading(a,b,n,16,ops)
            print(degree,a,b,*(f"{x:.7f}" for x in value),f"change={change:.2g}")
            if degree>12:
                assert np.max(abs(value-target(a,b))) < .25
