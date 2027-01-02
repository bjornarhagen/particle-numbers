"""Finite checks for the two comparison steps and the large-ring arithmetic."""
from fractions import Fraction as F
from itertools import product
from ring_affinity import exp_bracket
from ring_merge import unmerged
from ring_unit import unit
from ring_compress import aggregate
from ring_six_copies import masked

assert exp_bracket(F(1))[1]<3
for cells in product(range(5),repeat=5):
    xs=[j for j,t in enumerate(cells) for _ in range(t)]
    jump=sum(b-a+2 for a,b in zip(xs,xs[1:]))
    assert jump<=4+2*sum(cells)
    # Local reaction drift uses E[M(M-1)] >= E[M](E[M]-1).
    p=F(sum(cells),5)
    assert F(sum(j*(j-1) for j in cells),5)>=p*(p-1)
n=10**12
for m in (1,3,100,2**20+1):
    x,y=unit(n,m,aggregate(n,m))
    assert x<F(31,100000) and y>F(492,1000)
    assert masked(6,x,y)<F(1,100)
print("spread, local drift and shared-toggle controls passed")
