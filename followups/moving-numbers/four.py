"""Cubic samples on four equal pulses with an arithmetic sequence of primitives."""
from fractions import Fraction as Q
from triples import inverse, dot


r = Q(1,28)
pitch = 12*r
mu = 3*r
centers = [r*i for i in (3,15,21,25)]
knots = [mu*Q(2*i+1,2) for i in range(4)]
W = inverse([[1,x,x*x,x**3] for x in knots])


def carrier(s):
    z = min(abs(s-x) for x in centers)
    if z<=r:
        return Q(1)
    t = max(0,2-z/r)
    return t*t*(3-2*t)


def check(s):
    # Direct quadrature of both primitives, splitting at every join.
    edges = sorted({Q(0),s}|{x+k*r for x in centers for k in (-2,-1,1,2) if x+k*r<s})
    a = b = Q(0)
    for l,h in zip(edges,edges[1:]):
        for i,c in enumerate((7,32,12,32,7)):
            x = l+(h-l)*i/4
            y = carrier(x)*c*(h-l)/90
            a += y
            b += y*(s-x)
    return a,b


def normalized_rows(lam):
    # epsilon^4/N^2 times the actual sensing rows; lam here is epsilon squared.
    x = [900*lam*u for u in W[0]]
    y = [-86400*u for u in W[3]]
    z = [28800*u for u in W[2]]
    return x,[14*(b-2*a) for a,b in zip(x,y)],[196*c-392*b+385*a for a,b,c in zip(x,y,z)]


if __name__=="__main__":
    beta = -Q(337,20)*r*r
    for s,x in zip(centers,knots):
        for k in range(-16,17):
            h = k*r/16
            assert carrier(s+h)==1
            assert check(s+h)==(x+h,beta+pitch*x+x*h+h*h/2)
    print("primitive checks",4*33,"center relation",beta,pitch)
    for u in (0,Q(1,1024**2)):
        print("normalized row sums",*(float(sum(map(abs,v))) for v in normalized_rows(u)))
