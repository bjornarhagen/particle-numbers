"""Quadratic reading with two redundant entries to make symmetry explicit."""
from fractions import Fraction as F
from itertools import product
from ring_positive import table
from ring_eight_readings import basis


def view(i):
    if 1<=i<=6:
        g = (i-1)//3
        h = tuple(F(j==i)-F((j-1)//3==g,3) for j in range(1,7))
        return (0,*h,3)
    if i==0:
        return (1,0,0,0,0,0,0,0)
    return (-F(1,35),0,0,0,0,0,0,-F(36,35))


def multiply(x,y):
    a,*h,t = x
    b,*g,u = y
    return (a*b,*(a*v+b*w for v,w in zip(g,h)),a*u+b*t+sum(v*w for v,w in zip(h,g)))


def average(weights,fn):
    vectors = [fn(i) for i in range(len(weights))]
    return tuple(sum(q*x for q,x in zip(weights,col)) for col in zip(*vectors))


def mixtures():
    return ((0,*([F(1,7)]*6),F(1,14),F(1,14),0),
            (F(1,42),0,0,0,0,0,0,0,0,F(41,42)))


if __name__=="__main__":
    n = range(10)
    assert len(basis([view(i) for i in n]))==6
    assert len(basis([(1,*view(i)) for i in n]))==7
    for w in (0,F(1,12)):
        T = table(3,F(1,24),w)
        for i,j in product(n,repeat=2):
            assert average(T[i][j],view)==multiply(view(i),view(j))
    a,b = mixtures()
    assert sum(a)==sum(b)==1
    u,v = average(a,view),average(b,view)
    assert u[:-1]==v[:-1] and u[-1]-v[-1]==F(24,7)
    print("rank six, seven with count, final coordinate difference",u[-1]-v[-1])
