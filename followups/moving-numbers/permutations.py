"""The zero subspace bound for time-dependent invertible maps."""
from itertools import product
# With 1 normalized to the identity by time-dependent frame changes,
# one storage axis can rotate the primary into either direction.
# Enumerate length two and every possible pair of axis permutations.
from itertools import permutations
for d in (2,3):
    valid=0
    matrices=list(permutations(range(d)))
    for f,g in product(matrices,repeat=2):
        terminal=[0,f[0],g[0],g[f[0]]]
        if all(y!=0 for y in terminal[1:]):
            valid+=1
    assert (valid==0)==(d==2)
    print("dimension and valid length-two permutation programs",d,valid)
# Final-only approximation for binary words by a cyclic component.
# A phase 2*pi/(n+1) per zero keeps the all-one word distinct;
# the smallest distance to the decision boundary decreases with n.
from math import pi,cos
for n in (2,8,32,128):
    scores=[cos(2*pi*k/(n+1)) for k in range(n+1)]
    print("horizon and separation",n,round(1-max(scores[1:]),8))
