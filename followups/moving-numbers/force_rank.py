"""Matrix nullities over the rationals and a smooth ambiguity between grid points."""
from fractions import Fraction as Q
from math import sin,pi
from random import Random


def rank(rows):
    pivots={}
    for v in rows:
        u=list(map(Q,v))
        for j in range(len(u)):
            if not u[j]:
                continue
            if j not in pivots:
                pivots[j]=[a/u[j] for a in u]
                break
            u=[a-u[j]*b for a,b in zip(u,pivots[j])]
    return len(pivots)


for n in range(3,23):
    def row(h):
        v=[0]*(2*n+1)
        for j,c in [(-2,-1),(-1,2),(1,-2),(2,1)]:
            v[n+h+j]=c
        return v
    rows=[row(h) for h in range(2-n,n-1)]
    assert 2*n+1-rank(rows)==4
    odd=[[u[n+j]-u[n-j] for j in range(1,n+1)] for u in rows]
    assert n-rank(odd)==1
print("fixed-gain freedom on symmetric grids through radius 22: general 4, odd 1")
rng=Random(119)
g=lambda x:x**3+4*x+sin(pi*x)
for _ in range(1000):
    h=rng.uniform(-10,10)
    b=rng.randint(-4,4)
    assert abs(g(h+b)-g(b)-g(h-b)+g(-b)-6*b*h*h)<1e-10
assert abs(g(1)-g(.5)-g(0)+g(-.5)-.75)>1
print("continuous period-two perturbation cancels for 1000 integer offsets")
print("half offset distinguishes it")
