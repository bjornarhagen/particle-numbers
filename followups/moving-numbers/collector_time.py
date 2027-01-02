"""Exact expected clearing time for a small cascade, rates per pair inverse to volume."""
from fractions import Fraction as F
from functools import lru_cache
from math import log, sqrt


def cascade(h,scaled=True):
    volumes=[2**(h-j) if scaled else 2**h for j in range(h)]

    @lru_cache(None)
    def mean(x):
        if x[-1]:
            return F(0)
        rate=value=F(0)
        for i,n in enumerate(x[:-1]):
            if n>=2:
                y=x[:i]+(n-2,x[i+1]+1)+x[i+2:]
                a=F(n*(n-1),2*volumes[i])
                rate+=a
                value+=a*mean(y)
        return (1+value)/rate

    t=mean((2**h,)+(0,)*h)
    return t,sum(volumes),mean.cache_info().currsize


def gate_bound(h,alpha=.01):
    theta=.625
    return (h*log(2)-(h+1)*log(1-theta)-log(alpha))/theta


if __name__=="__main__":
    for h in range(1,7):
        for scaled in (True,False):
            t,v,n=cascade(h,scaled)
            assert v<=t<=2*v
            print("height, tapered, mean, total volume, states",h,scaled,round(float(t),5),v,n)
    for h in (4,8,12,16):
        print("slots, transport distance, bound on gate time at 99%",2**h,int(sqrt(2**h))-1,
              round(gate_bound(h),3))
