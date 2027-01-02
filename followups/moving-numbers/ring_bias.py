"""Compare direct killed systems with the Fourier return identity."""
from itertools import product
from math import cos, sin, tau
from fractions import Fraction as F
from ring_walk import killed


def read(n,a,k,q,delta):
    def jumps(j):
        for b in (-1,1):
            yield (j+b)%n,a*(1+b*delta)
    v=killed(n,jumps,lambda j:k*int(j==0),q)
    return sum(v)/n,v[0]


def transform(n,a,k,q,delta):
    terms=[]
    for j in range(n):
        t=tau*j/n
        x=q+2*a*(1-cos(t))
        y=2*a*delta*sin(t)
        terms.append(x/(x*x+y*y))
    g=sum(terms)/n
    return k/(n*q*(1+k*g)),k*g/(1+k*g)


if __name__=="__main__":
    checks=0
    for n,a,k,q in product(range(2,14),(1,3),(1,2),(1,5)):
        prev=None
        for j in range(7):
            delta=F(j,6)
            x,y=read(n,a,k,q,delta)
            m,b=transform(n,a,k,q,float(delta))
            assert max(abs(x-m),abs(y-b))<1e-12
            assert (x,y)==read(n,a,k,q,-delta)
            if prev:
                assert ((x>prev[0] and y<prev[1]) if n>=3 else (x,y)==prev)
            prev=x,y
            checks+=1
    print("positive-bias grid and reversed controls",checks)
