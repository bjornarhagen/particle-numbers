"""Positive-rate generating functions for a censored comparison time."""
from fractions import Fraction as F
from functools import lru_cache
from pivot_time import limit


@lru_cache(None)
def laplace(n,m,r,s):
    if n+m==0:
        return F(1)
    z=F(0)
    if n:
        z+=n*laplace(m,n-1,r,s)
    if m and r:
        z+=m*r*laplace(m-1,n,r,s)
    return z/(n+m*r+s)


def scaled(h,c):
    j=sum(F(1,k) for k in range(1,h+1))
    return 2*j-F(1,h)+(h-j)/(2+c)+F(h-1)/(1+c)


if __name__=="__main__":
    r=F(1,10**10)
    cases=0
    for h in range(1,16):
        assert scaled(h,0)==limit(h)
        for c in (F(1,10),1,10):
            s=r*c
            transform=laplace(h,h-1,r,s)
            cost=(1-transform)/s
            assert abs(cost-scaled(h,c))<F(1,10**6)
            cases+=1
    print("exact transform checks",cases)
    for c in (0,1,10,1000):
        print("H=10 relative timeout rate, limiting mean cost",c,float(scaled(10,c)))
