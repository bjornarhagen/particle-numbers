"""Independent area by clipping a launch square by the receiving half-plane."""
from fractions import Fraction as Q


def clip(c, x, y):
    v = [(x+i*Q(1, 2), y+j*Q(1, 2)) for i,j in [(-1,-1),(1,-1),(1,1),(-1,1)]]

    def side(pt):
        u, z = pt
        t = (z-u)/2
        return u+t-c*t-1

    points = []
    for A,B in zip(v,v[1:]+v[:1]):
        a,b = side(A),side(B)
        if a <= 0:
            points.append(A)
        if a*b < 0:
            points.append(tuple((a*t-b*s)/(a-b) for s,t in zip(A,B)))
    return abs(sum(u*z-v*w for (u,v),(w,z) in zip(points,points[1:]+points[:1])))/2


for i in range(-200,201):
    c = Q(i,100)
    p,q = clip(c,0,2),clip(c,2,0)
    assert p+q==1
    gap = (4*abs(c)-5*c*c)/(1-c*c) if abs(c)<Q(1,2) else 1
    assert p-q == (gap if i>=0 else -gap)
print("802 square clips agree")
