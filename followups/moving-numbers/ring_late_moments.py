"""A graded family with an exact launch threshold."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
from ring_four_signatures import point


def weights(r):
    assert r>=2
    scale = r*(r+1)//2
    v = [F(i+1,scale) for i in range(r)]
    h = [(-1)**i*comb(r-1,i) for i in range(r)]
    eps = F(1,2*scale*max(map(abs,h)))
    return v,h,eps


def graded(r,s):
    v,h,eps = weights(r)
    n = r+5
    # E,a,Y+,Y-,Z,X0,...,X(r-1)
    def row(i,j):
        if i>j:
            return row(j,i)
        if i==0:
            return point(n,j)
        if i==1:
            if j==1 or j==4:
                return point(n,j)
            if j in (2,3):
                return (0,0,F(1,2),F(1,2),0)+(0,)*r
            return (0,)*5+tuple(v)
        if j<=3:
            sign = 1 if i==j else -1
            return (0,)*5+tuple(x+sign*s*eps*z for x,z in zip(v,h))
        return point(n,4)
    return [[row(i,j) for j in range(n)] for i in range(n)]


def gap(r,p):
    v,h,eps = weights(r)
    k = r-1
    return eps*(-1)**k*factorial(k)**2*(p*v[0])**k


def check(t):
    n = range(len(t))
    for i,j in product(n,repeat=2):
        assert t[i][j]==t[j][i] and min(t[i][j])>=0 and sum(t[i][j])==1
    def mul(w,i):
        return tuple(sum(x*y for x,y in zip(w,col) if x and y) for col in zip(*t[i]))
    for i,j,k in product(n,repeat=3):
        assert mul(t[i][j],k)==mul(t[j][k],i)


if __name__=="__main__":
    for r in range(2,9):
        v,h,eps = weights(r)
        for j in range(r-1):
            assert sum(x**j*u for x,u in zip(v,h))==0
        for s in (0,1):
            check(graded(r,s))
        assert gap(r,F(1))==factorial(r-1)*eps*sum(x**(r-1)*u for x,u in zip(v,h))
        print("names, source threshold, table threshold, signal",r+5,r+1,r+2,gap(r,F(1)))
