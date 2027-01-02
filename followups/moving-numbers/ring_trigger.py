"""Rational tail bounds for a parity-dependent reaction on 256 sites."""
from fractions import Fraction as F
from ring_affinity import exp_bracket

K=10**6


def exp_upper(t):
    if t==0:
        return F(1)
    lo,hi=exp_bracket(abs(t),max(80,2*int(abs(t))+12))
    return hi if t>0 else 1/lo


def down(forward,backward,deadline,advance,r):
    # Upper bound for failing to advance by a given distance.
    assert 0<r<1
    return exp_upper(deadline*(forward*(r-1)+backward*(1/r-1)))/r**advance


def premature(t,h,r):
    assert r>1
    return 2*exp_upper(t*(r+1/r-2))/r**h


def bounds():
    assert exp_bracket(F(7,10))[0]>2
    # H(2^20) <= 1 + 20 log(2) < 15
    d=F(36,K)
    u=premature(387,128,F(59,50))
    v=down(F(3,2),F(1,2),160,64,F(18,25))
    w=down(2,0,223,256,F(3,5))
    # A positive prefix of exp(K) exceeds K^2/2.
    tail=F(2,K*K)
    even=d+u
    odd=(1-d-u-v-F(3,K)-tail)*(1-w-F(2,K)-tail-F(1,K)-tail)/2
    return d,u,v,w,even,odd


if __name__=="__main__":
    d,u,v,w,x,y=bounds()
    for name,t in zip(("collapse","premature","first approach","second approach",
                       "even upper","odd lower"),(d,u,v,w,x,y)):
        print(name,"%.12g"%float(t))
    assert u<F(52,K) and v<F(3,10**7) and w<F(3,10**21)
    assert x<F(88,K) and y>F(4999,10000)
