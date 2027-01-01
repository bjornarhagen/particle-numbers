"""Finite tests including mesh and coupling changes, independent of the formal coefficient truncation."""
from fractions import Fraction as Q
from itertools import product
import numpy as np
from triples import reader, target
from integral import operators, evolve


def sweep(n,den,pairs,degree):
    R = np.array(reader(Q(1,den),n),float)
    worst = np.zeros(3)
    errors = 0
    worst_change = 0
    ops = operators(degree)
    for a,b in pairs:
        p,c = evolve(a,b,n,den,ops)
        z = abs(R@p-target(a,b))
        errors += int(np.max(z) >= .5)
        worst = np.maximum(worst,z)
        worst_change = max(worst_change,c)
    print("degree, inverse coupling, cases, failures, max errors",degree,den,len(pairs),errors,
          *(f"{v:.4g}" for v in worst))
    return errors,worst,worst_change


words = list(product((-1,0,1),repeat=3))
pairs = list(product(words,repeat=2))
for degree in (12,18,26):
    fails,err,change = sweep(1,16,pairs,degree)
    if degree >= 18:
        assert not fails and max(err)<.1 and change<1e-15
held = [((a,-b,c),(b,a,d)) for a,b,c,d in product((-3,1,3),repeat=4)]
for d in (4,8,16,32,64,256,4096,65536):
    fails,err,change = sweep(3,d,held,22)
    if d==16:
        assert not fails and max(err)<.5
