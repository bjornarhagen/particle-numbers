"""Exact Taylor coefficients of the planar second motion."""
from fractions import Fraction as Q
from itertools import product


def row(L):
    x,y,r,s=map(Q,L)
    u,v=Q(0),Q(1)
    jets=[]
    for n in range(1,9):
        u,v=(u*x+v*r)/n,(u*y+v*s)/n
        jets.append(u)
    return jets


def compose(f):
    p,q,r=f[:3]
    return p*p,p*q+q*p*p,p*r+2*p*q*q+r*p**3


if __name__=="__main__":
    passed=active=0
    for L in product(range(-3,4),repeat=4):
        f=row(L)
        if not f[0]:
            assert not any(f)
            continue
        active+=1
        lhs=compose(f)
        ok=all(a==f[0]*b for a,b in zip(lhs,f))
        x,y,r,s=L
        assert ok==(x+s==0 and x*s-y*r==0)
        if ok:
            assert not any(f[1:])
            passed+=1
    print("active matrices, passed through third order",active,passed)
    f=row((0,-1,1,0))
    assert compose(f)[:2]==tuple(f[:2]) and compose(f)[2]!=f[2]
    print("rotation, f and composite",f[:3],compose(f))
