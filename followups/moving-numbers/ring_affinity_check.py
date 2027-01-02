"""Enumerate short product laws and check simple and tilted tests."""
from fractions import Fraction as F
from itertools import product
from math import prod
from ring_affinity import multiplier,dot

p=(F(1,2),F(1,3),F(1,6))
r=p[::-1]
lo,hi=multiplier(p,r,8)
score=tuple((a+b)/2 for a,b in zip(lo,hi))
bound=max(dot(p,hi),dot(r,[1/x for x in lo]))
for n in range(1,8):
    errp=errr=F(0)
    for obs in product(range(3),repeat=n):
        if prod(score[j] for j in obs)>1:
            errp+=prod(p[j] for j in obs)
        else:
            errr+=prod(r[j] for j in obs)
    assert max(errp,errr)<=bound**n
print("seven complete product distributions checked")
