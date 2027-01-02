"""Literal draws with replacement versus a finite-population control."""
from fractions import Fraction as F
from itertools import product
from ring_sample import recover, standards

response=standards(5,1,1,1)
for H in range(2,25):
    for b in range(H+1):
        x="B"*b+"C"*(H-b)
        both=[response[int(u!=v)] for u,v in product(x,repeat=2)]
        assert recover(H,H,sum(both)/len(both),response)==(2*b-H)**2
        off=[response[int(u!=v)] for j,u in enumerate(x) for k,v in enumerate(x) if j!=k]
        raw=recover(H,H,sum(off)/len(off),response)
        assert raw==F(H*((2*b-H)**2-H),H-1)
print("replacement and exclusion checked through size 24")
