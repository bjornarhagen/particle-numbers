"""An exactly level carrier with four active points and one quiet point."""
from fractions import Fraction as Q
from triples import inverse, dot, launch
from moments import response


r = Q(1,16)
points = [j*r for j in (2,5,9,12,15)]


def shape(s):
    if s < r:
        t = s/r
        return t*t*(3-2*t)
    if s <= 13*r:
        return Q(1)
    if s <= 14*r:
        t = (14*r-s)/r
        return t*t*(3-2*t)
    return Q(0)


def row(s):
    if r<=s<=13*r:
        f = Q(1)
        F = s-r/2
        J = F*F/2+r*r/40
    else:
        assert 14*r<=s<=1
        f = Q(0)
        F = 13*r
        J = F*(s-7*r)
    return [f,F,J,f*F*F,F**3]


M = list(map(row,points))
W = inverse(M)


def rows(e,n=1):
    mu = Q(2,15*n)
    x = [16*v/(mu*e)**2 for v in W[0]]
    y = [-1536*v/(mu*e*e)**2 for v in W[4]]
    z = [512*v/(mu*e*e)**2 for v in W[3]]
    return x,[14*(b-2*a) for a,b in zip(x,y)],[196*(c-2*b)+385*a for a,b,c in zip(x,y,z)]


if __name__ == "__main__":
    for i,w in enumerate(W):
        assert [dot(w,c) for c in zip(*M)]==[int(j==i) for j in range(5)]
    print("row norms",*(f"{float(sum(map(abs,w))):.6g}" for w in W))
    for e in (Q(1,8),Q(1,16),Q(1,512)):
        print("scaled norms",e,*(f"{float(sum(map(abs,w))*e**4):.7g}" for w in rows(e)))
    for offset in (-r,0,r):
        assert [shape(s+offset) for s in points]==[1,1,1,1,0]
