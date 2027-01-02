"""Use an independent probability recurrence and explicit first-visit races."""
from fractions import Fraction as F
from ring_unit import binom_errors,unit


def law(p,n):
    a=[1]
    for _ in range(n):
        a=[(1-p)*x+p*y for x,y in zip(a+[0],[0]+a)]
    return a


a,b=F(54,1000),F(457,1000)
assert (sum(law(a,22)[5:]),sum(law(b,22)[:5]))==binom_errors(a,b,22,5)
miss=F(1)
for j in range(12):
    miss*=1-F(1,3)
assert miss==F(2,3)**12
for n in (4096,8192,16384,32768):
    oldx,oldy=unit(n,1)
    for m in (2,3,4):
        x,y=unit(n,m)
        assert oldx<x and y<oldy and 0<y<1
        oldx,oldy=x,y
print("binomial convolution, encounter races and monotonicity verified")
