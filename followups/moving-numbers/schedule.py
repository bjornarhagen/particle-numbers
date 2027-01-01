"""Exact worst case at suboptimal rational gains and a scheduled scale control."""
from fractions import Fraction as F
from math import sqrt
from itertools import product


for n in range(1,32):
    r=n
    k=F(2*r-1,2*r)
    assert k*k+k/r<=1
    delta=1/sum((2*r+2*t+1)*k**(-t) for t in range(1,n+1))
    x,d=F(0),F(1)
    for t in range(n):
        x,d=k*(x+d/r)+delta,k*d-delta
    assert r*x/d==n+F(1,2)
print("rational all-plus tie witnesses",31)
for n in range(1,10):
    ell=1/(2*n)
    for word in product((-1,1),repeat=n):
        x,d=0,1
        lost=0
        for t,b in enumerate(word,1):
            s=b*sqrt(ell/(1-(t-1)*ell))
            y=s*d
            d*=sqrt(1-s*s)
            x,z=(sqrt(t-1)*x+y)/sqrt(t),(sqrt(t-1)*y-x)/sqrt(t)
            lost+=z*z
            r=sqrt((1-t*ell)*t/ell)
            assert abs(x*r/d-sum(word[:t]))<1e-10
            assert abs(x*x+d*d+lost-1)<1e-10
        assert abs(d-sqrt(0.5))<1e-12 and abs(r-n)<1e-12
print("scheduled reference compared at all prefixes",2**10-2)
