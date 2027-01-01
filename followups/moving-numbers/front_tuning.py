"""Coupling that minimizes the sharp gain. Work in logs for long chains."""
from math import sin, cos, tan, log, exp, sqrt, pi, e


def log_gain(n,d):
    return -log(d*cos(d))-(n-1)*log(sin(d))


def slope(n,d):
    return tan(d)-(n-1)/tan(d)-1/d


def optimum(n):
    a,b=0,pi/2
    for _ in range(60):
        mid=(a+b)/2
        if slope(n,mid)>0:
            b=mid
        else:
            a=mid
    return (a+b)/2


if __name__=="__main__":
    for n in (1,2,4,8,12,32,128,1024,10000,1000000):
        d=optimum(n)
        k=exp(log_gain(n,d))
        c=(pi/2-d)*sqrt(n)
        assert abs(slope(n,d))/sqrt(n)<1e-8 and .5<c<1.1
        print(n,"delta %.9g gain %.8g scaled gap %.8g gain/sqrt(n) %.8g"%(d,k,c,k/sqrt(n)))
    assert abs(k/sqrt(n)-2*sqrt(e)/pi)<.002
