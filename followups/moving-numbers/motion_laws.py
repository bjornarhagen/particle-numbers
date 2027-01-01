"""Remove one condition at a time from the scalar consistency test."""
from math import sin, cos, pi, asinh, sinh, sqrt
from itertools import product


def K(a,b):
    return sin(pi*a/2)*sin(pi*b/2)


def rotate(z,a,b):
    u,v,w=z
    c,s=cos(pi*a/2),sin(pi*a/2)
    u,w=c*u-s*(w-1),1+s*u+c*(w-1)
    c,s=cos(pi*b/2),sin(pi*b/2)
    return c*u-s*v,s*u+c*v,w


def h(x):
    return x*(1+x*x)/2


def nonlinear(x,y):
    return 2/sqrt(3)*sinh(asinh(3*sqrt(3)*h(x)*h(y))/3)


def step(z,b):
    u,v,w=z
    return u,v+nonlinear(u,w+b)-nonlinear(u,w),w+b


if __name__=="__main__":
    vals=[j/4 for j in range(-6,7)]
    blank=[(1,2,3),(2,-1,4),(-3,-1,-7)]
    for a,b in product(vals,repeat=2):
        p=sum(rotate(z,a,b)[1] for z in blank)/3
        assert abs(p-K(a,b))<1e-14
        assert abs(nonlinear(a,nonlinear(a,b))-nonlinear(nonlinear(a,a),b))<1e-13
        assert abs(step((a,0,0),b)[1]-nonlinear(a,b))<1e-14
        z=step(step((a,1,2),b),a)
        assert abs(z[1]-step((a,1,2),a+b)[1])<1e-13
    assert K(1,1)==1 and K(0,1)==0
    gap=K(1,K(1,.5))-K(K(1,1),.5)
    assert gap>.18
    print("rotation grouping gap %.9f"%gap)
    assert abs(nonlinear(2,2)-4)>.1
    mix=sum(step((u+1,0,0),.5)[1] for u in (-1,1))/2
    assert abs(mix-.5)>.05
    print("point vs two-lobe blank",nonlinear(1,.5),mix)
