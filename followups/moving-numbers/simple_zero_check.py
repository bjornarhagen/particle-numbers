"""Iterate the characteristic equations before sampling."""
from fractions import Fraction as Q
from moments import area, phi, psi
from sixth import D, P, mult, signal, trim
from simple_zero import f


carrier=[(tuple(f),((Q(1),),)*4,())]
for g,h in [(phi,phi),(psi,phi),(phi,psi),(psi,psi)]:
    v=[((Q(1),),(trim(g),(),(),()),())]
    H=[((Q(1),),((),(),trim(h),()),())]
    for j in range(9):
        seed=mult(carrier,v)
        y=signal(mult(H,D(seed))).get((),[Q(0)]*5)
        assert y[1]==(area(g)*area(h) if j==0 else 0)
        v=P(mult(carrier,P(seed)))
    print("nine orders checked at s=1/2, area product",area(g)*area(h))
