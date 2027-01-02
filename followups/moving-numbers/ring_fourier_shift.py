"""Convolve the actual offset law and check the one-dimensional reduction."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from ring_fourier import SETTINGS,cos5,offsets

s=10**26
z=F(isqrt(5*s*s),s)
for q,r in SETTINGS:
    for counts in ((1,0,0,0,0),(1,1,1,1,1),(2,1,0,0,1),(1,2,3,4,5),(0,2,0,5,3)):
        v=[F(x,sum(counts)) for x in counts]
        h=sum(v[i]*v[j]*cos5(i-j,z) for i,j in product(range(5),repeat=2))
        for x,y in product(range(5),repeat=2):
            observed=sum(v[i]*v[j]*v[k]*offsets(x-i+k,y-j+k,r,z)
                         for i,j,k in product(range(5),repeat=3))
            assert abs(observed-(1-h)/25-h*offsets(x,y,r,z))<F(1,10**25)
        print(q,counts,"retained fraction",round(float(h),8))
