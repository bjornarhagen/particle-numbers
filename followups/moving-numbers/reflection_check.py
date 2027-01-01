"""The first surviving divided moment moves to a higher degree on every power."""
from math import comb, factorial
from fractions import Fraction as Q


for k in range(1,17):
    # (delta_1 - delta_0) raised to convolution power k.
    w=[(-1)**(k-i)*comb(k,i) for i in range(k+1)]
    v=[Q(sum(a*i**j for i,a in enumerate(w)),factorial(j)) for j in range(k+1)]
    assert v==[0]*k+[1]
    assert sum(a*2**i for i,a in enumerate(w))==1
    print("power, variation, first visible moment",k,sum(map(abs,w)),v.index(1))
