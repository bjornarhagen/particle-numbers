"""Form the relative hop law from two independent single-particle biases."""
from itertools import product
from fractions import Fraction as F
from ring_walk import killed
from ring_bias import read

for n,b,c in product((2,3,6),range(-3,4),range(-3,4)):
    def jumps(j):
        for sign in (-1,1):
            yield (j+sign)%n,F(3+sign*b,6)
            yield (j-sign)%n,F(3+sign*c,6)
    v=killed(n,jumps,lambda j:int(j==0),1)
    assert (sum(v)/n,v[0])==read(n,1,1,1,F(b-c,6))
print("147 individual-walk comparisons")
