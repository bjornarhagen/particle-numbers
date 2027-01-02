"""Monotonicity checks on the two conditional moments."""
from fractions import Fraction as F
from itertools import product
from ring_relaunch import moments

for H in range(2,151):
    L=H
    row=[moments(L,H,a,H,0)[0] for a in range(H+1)]
    assert all(x<y for x,y in zip(row,row[1:]))
    for n in (5,6,19):
        L=6*n+19*(H-2)
        for a in (0,1,L//2,L):
            vals=[moments(L,H,a,H-c,c)[1] for c in range(H//2+1)]
            assert all(x<y for x,y in zip(vals,vals[1:]))
print("conditional-order checks through 150 heavies")
