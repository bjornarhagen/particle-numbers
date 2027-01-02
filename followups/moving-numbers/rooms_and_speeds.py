"""Contact rates from independent location or velocity draws. No pair label test."""
from fractions import Fraction as F
from itertools import product


def rooms(t,r):
    # L, B, C distributions. Omit the third room at t=1.
    assert t>=1 and 0<=r<=1
    w=(1/(2*t),1/(2*t),1-1/t)
    b=((1+r)/2,(1-r)/2,0)
    c=(b[1],b[0],0)
    return tuple(tuple(sum(x*y/z for x,y,z in zip(u,v,w) if z) for v in (w,b,c))
                 for u in (w,b,c))


def speeds(t,r):
    assert 0<t<=1 and 0<=r<=1
    def draw(v,a):
        return ((v,(1+a)/2),(-v,(1-a)/2))
    distributions=(draw(1,F(0)),draw(t,r),draw(t,-r))
    return tuple(tuple(sum(p*q*abs(x-y) for x,p in a for y,q in b) for b in distributions)
                 for a in distributions)


def matrix(like,mixed):
    return ((1,1,1),(1,like,mixed),(1,mixed,like))


if __name__=="__main__":
    count=0
    for i,j in product(range(1,31),range(31)):
        t,r=F(30,i),F(j,30)
        assert rooms(t,r)==matrix(t*(1+r*r),t*(1-r*r))
        assert speeds(1/t,r)==matrix((1-r*r)/t,(1+r*r)/t)
        count+=2
    print("exact rate matrices",count)
    for t,r in ((F(1),F(1,2)),(F(3,2),F(2,3))):
        print("room rates",*rooms(t,r)[1][1:],"speed rates",*speeds(1/t,r)[1][1:])
