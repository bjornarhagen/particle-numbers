"""Exact polynomial moments and a full load, use, undo sequence."""
from fractions import Fraction as Q
from math import pi
from local_divider import drive, packet


if __name__=="__main__":
    def primitive(y):
        return 30*sum(c*(y**(j+4)/(j+4)+Q(1,2)*y**(j+3)/(j+3)) for j,c in enumerate([1,-2,1]))
    assert primitive(Q(1))==1 and primitive(Q(1,2))==Q(27,64)
    print("exact half coverage",primitive(Q(1,2)))
    d,n,_=packet(7.)
    c=-1.25
    x,y,a,b,p=drive((0.,0.,d,n,0.),5*pi,2000)
    out=0.
    q=work=0.
    for sign in (1,-1):
        work+=sign*c*p
        q-=sign*c*c/2
        if sign==1:
            out+=work
    assert q==work==0 and abs(out+8.75)<1e-7
    r=drive((x,y,a,b,p),15*pi,6000,q)
    assert max(abs(i-j) for i,j in zip(r,(0.,0.,d,n,0.)))<1e-7
    print("delivery after uncompute",round(out,6))
    for e in (-.005,.005):
        for f in (-.003,.003):
            assert abs((n+e)/(d+f)-7)<=(abs(e)+7*abs(f))/(d-abs(f))+1e-12
    print("channel error corners",4)
