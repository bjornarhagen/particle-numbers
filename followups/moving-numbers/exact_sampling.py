"""Exact equal-prior optimal error from binomial counts under a two-point promise."""
from fractions import Fraction as Q
from math import comb
from fibonacci_noise import required


def overlap(t,s):
    def mass(x,a):
        return a**x*(t-a)**(s-x)
    return Q(sum(comb(s,x)*min(mass(x,t//2),mass(x,t//2+1)) for x in range(s+1)),2*t**s)


def mass_bounds(t,s,a):
    # Scale the largest binomial mass to 10^22. Round the rest outwards from the mode.
    m=(s+1)*a//t
    low=[0]*(s+1)
    high=low.copy()
    low[m]=high[m]=10**22
    for step in (-1,1):
        x=m
        b=a if step==1 else t-a
        while 0<=x+step<=s:
            i=x if step==1 else s-x
            num,den=(s-i)*b,(i+1)*(t-b)
            low[x+step]=low[x]*num//den
            high[x+step]=(high[x]*num+den-1)//den
            x+=step
    return low,high


def bracket(t,s):
    l,h=mass_bounds(t,s,t//2)
    u,v=mass_bounds(t,s,t//2+1)
    def bound(x,y,a,b):
        return Q(sum(min(i*b,j*a) for i,j in zip(x,y)),2*a*b)
    return bound(l,u,sum(h),sum(v)),bound(h,v,sum(l),sum(u))


def locate(t):
    lo,hi=required(t)-1,2*t*t
    while lo+1<hi:
        m=(lo+hi)//2
        a,b=bracket(t,m)
        if a>Q(1,10):
            lo=m
        else:
            assert b<=Q(1,10)
            hi=m
    assert bracket(t,lo)[0]>Q(1,10)>=bracket(t,hi)[1]
    print("certified central-pair minimum",t,hi)
    return hi


if __name__=="__main__":
    for t in (3,5,8,13):
        lo,hi=0,10*t*t
        while hi-lo>1:
            m=(lo+hi)//2
            if overlap(t,m)>Q(1,10):
                lo=m
            else:
                hi=m
        assert required(t)<=hi and overlap(t,hi)<=Q(1,10)<overlap(t,hi-1)
        print("T, necessary bound, actual minimum for pair",t,required(t),hi)
        assert locate(t)==hi
    locate(144)
