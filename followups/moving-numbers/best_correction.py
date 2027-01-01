"""Interval-optimal depth for polynomial rescaling of a raw pair."""
from fractions import Fraction as Q
from math import atanh,tanh,sqrt,log2,ceil


def step(n,z,lower):
    c=2/(1+lower)
    g=c*(2-c*z)
    return n*g,z*g,4*lower/(1+lower)**2


def gate(n,z,lower,depth):
    for i in range(depth):
        n,z,lower=step(n,z,lower)
    return n,z,lower


def depth_for(d):
    return ceil(log2(atanh(sqrt(d))/atanh(d)))


if __name__=="__main__":
    n=0
    for i in (1,3,10,30,50):
        d=Q(i,100)
        k=depth_for(float(d))
        a,b,w=gate(-3*d*d,d*d,d*d,k)
        assert b==w and b>=d and a/b==-3
        assert gate(0,d*d,d*d,k-1)[1]<d
        for j in range(51):
            z=d*d+(1-d*d)*j/50
            a,b,t=gate(4*z,z,d*d,k)
            assert w<=b<=1 and t==w and a/b==4
            n+=1
        print("lower scale, correction layers, guaranteed scale",d,k,round(float(w),8))
    print("rational scale tests",n)
    for k in range(1,7):
        a,b=.00000001,.9
        for _ in range(80):
            x=(a+b)/2
            if tanh(2**k*atanh(x))**2>=x: b=x
            else: a=x
        print("depth and fixed lower threshold",k,round(b,9))
