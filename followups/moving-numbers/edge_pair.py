"""Ideal one-sided velocities, clipped inverse and checks at and across zero."""
from itertools import product
from math import asin, sin, cos, tan, hypot
from fractions import Fraction as Q


delta=1/8


def front(a,b):
    return cos(delta*a),-sin(delta*a)*cos(delta*b),sin(delta*a)*sin(delta*b)


def factor(t):
    t=min(abs(t),delta)
    return asin(t)/t if t else 1.


def decode(j1,j2):
    y=max(-delta**2,min(delta**2,j2))
    r=hypot(j1,y)
    return y*factor(r)*factor(y/r)/delta**2 if r else 0.


if __name__=="__main__":
    d=Q(1,8)
    cb=d/(3*(1-d*d)**2)
    ky=(1/(1-d*d)+cb*(d*d+d))/(d*d)
    assert cb+ky<Q(6545,100)
    print("gain bounds",cb,ky,float(cb+ky))
    vals=[i/8 for i in range(-8,9)]
    count=0
    for a,b in product(vals,repeat=2):
        j,x,y=front(a,b)
        assert abs(decode(x,y)-a*b)<1e-14
        for u,v in product((-1e-3,-1e-8,0.,1e-8,1e-3),repeat=2):
            assert abs(decode(x+u,y+v)-a*b)<=float(cb)*abs(u)+float(ky)*abs(v)+2e-15
            count+=1
    print("perturbed pairs",count)
    other=asin(tan(delta/4)/2)/delta
    a=front(.25,.25)
    b=front(.5,other)
    assert abs(a[2]-b[2])<1e-17 and abs(a[1]-b[1])>.02 and .5*other-.0625>2e-5
    print("terminal collision products",.0625,.5*other)
