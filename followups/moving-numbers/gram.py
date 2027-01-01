"""Independent check using a rational Gram determinant and an exact late error."""
from fractions import Fraction as Q
from itertools import product


def possible(k,b):
    t=k*k
    return 1>=t and 1>=t*(1+b*b) and (1-t)**2>=b*b*t


for b in range(1,10):
    lo=Q(0)
    hi=Q(1)
    for _ in range(80):
        m=(lo+hi)/2
        if possible(m,b):
            lo=m
        else:
            hi=m
    assert lo*lo+b*lo<=1<hi*hi+b*hi
print("rational certificates on nine shears, 80 bisections each")
assert possible(Q(618033,10**6),1) and not possible(Q(618034,10**6),1)
for n in range(1,100):
    # On a tighter rational gain, the worst additive errors reach the tie exactly.
    d=Q(3,5)**n
    u=n*d
    err=d/(2*n+3)
    assert (u+err)/(d-err)==n+Q(1,2)
print("tie cases for equal and opposite coordinate errors",99)
