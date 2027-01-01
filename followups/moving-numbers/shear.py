"""Optimal norm-preserving completion of a single projective shear."""
from math import sqrt
from itertools import product


def columns(b):
    k=2/(sqrt(4+b*b)+abs(b))
    if not b:
        return [(1,0,0),(0,1,0),(0,0,1)]
    t=sqrt(1-k*k)
    u=(k,0,t)
    v=(k*b,k,-b*k*k/t)
    w=tuple(u[(i+1)%3]*v[(i+2)%3]-v[(i+1)%3]*u[(i+2)%3] for i in range(3))
    return [u,v,w]


def dot(x,y):
    return sum(u*v for u,v in zip(x,y))


for b in (-4,-2,-1,-0.5,0,0.5,1,2,4):
    M=columns(b)
    for i,j in product(range(3),repeat=2):
        assert abs(dot(M[i],M[j])-(i==j))<1e-12
    for x in range(-8,9):
        y=[a*x+b0 for a,b0 in zip(*M[:2])]
        assert abs(y[0]/y[1]-x-b)<1e-12
        assert abs(dot(y,y)-x*x-1)<1e-10
    print("offset, optimal gain",b,round(M[0][0],9))
phi=(1+sqrt(5))/2
assert abs(columns(1)[0][0]*phi-1)<1e-14
k=1/phi
for n in (1,10,50,100):
    print("n additions of one, reference amplitude, safe absolute error below",
          n,f"{k**n:.4g}",f"{k**n/(2*n+3):.4g}")
