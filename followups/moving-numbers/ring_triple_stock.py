"""Recover a packet from 3X+2B or 3X+I+A+B using known rates."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from ring_memory import formula


def prepare(x,k,y):
    return tuple(k*r+s for r,s in zip(x,y))


def observe_packet(x):
    # S5 and J5 after subtracting the all-I, all-B baseline at these totals.
    i,a,b,c=x
    l=i+a
    w=l+2*(b+c)
    return w,F(l*(w-1),2),*formula(i,a,b,c)


def candidates(obs,k,stock):
    w,r,s,j=obs
    if w<=1:
        assert k>=2 and w==stock[0]+stock[1]+2*sum(stock[2:])
        return [(0,0,0,0)]
    l=2*r/(w-1)
    h=(w-l)/2
    assert l==int(l) and h==int(h)
    l,h=int(l),int(h)
    g=l+h-2
    if not g:
        assert w==stock[0]+stock[1]+2*sum(stock[2:])
        return [(0,0,0,0)]
    def root(d):
        u=isqrt(int(d))
        assert u*u==d
        return u
    v=root(h*h+8*s/g)
    m=h*(l-4*h+3)-g
    z=root(m*m+16*g*j)
    out=set()
    for sign,t in product((-1,1),repeat=2):
        a=F(-m+sign*z,2*g)
        b=F(h+t*v,2)
        x=tuple((w-r)/k for w,r in zip((l-a,a,b,h-b),stock))
        if all(t>=0 and t==int(t) for t in x):
            out.add(tuple(map(int,x)))
    return sorted(out)


if __name__=="__main__":
    for y in ((0,0,2,0),(1,1,1,0)):
        for x in product(range(10),repeat=4):
            obs=observe_packet(prepare(x,3,y))
            assert candidates(obs,3,y)==[x]
        print("10,000 packets recovered with",y)
    x=(10**15+5,7,10**22,10**22-1)
    y=(0,0,2,0)
    assert candidates(observe_packet(prepare(x,3,y)),3,y)==[x]
    print("large integer check",x)
