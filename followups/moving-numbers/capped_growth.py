"""Exact first and second moments for counted, capped population growth."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from collections import defaultdict


def step(x,L):
    return tuple(sum(a*b for a,b in zip(row,x)) for row in L)


def thin(z,N):
    m=sum(z)
    h=min(m,N)
    for x in product(*(range(min(t,h)+1) for t in z)):
        if sum(x)==h:
            p=Q(prod(comb(t,r) for t,r in zip(z,x)),comb(m,h))
            yield x,p,Q(m,h)


def moments(L,x,N,k):
    dist={x:(Q(1),Q(1))}
    for _ in range(k):
        out=defaultdict(lambda:[Q(),Q()])
        for state,(a,b) in dist.items():
            for y,p,g in thin(step(state,L),N):
                out[y][0]+=p*g*a
                out[y][1]+=p*g*g*b
        dist=out
    e=sum(sum(y)*a for y,(a,b) in dist.items())
    s=sum(sum(y)**2*b for y,(a,b) in dist.items())
    return e,s/e**2-1


if __name__=="__main__":
    L=((1,1,1),(1,1,1),(1,1,3))
    for N in (1,2,5,10):
        x=(0,0,1)
        for k in range(1,9):
            x=step(x,L)
            mean,rv=moments(L,(0,0,1),N,k)
            bound=(1+Q(1,3*N))**(k-1)-1
            assert mean==sum(x) and 0<=rv<=bound
        print("N, exact total, relative variance, bound",N,int(mean),round(float(rv),6),round(float(bound),6))
