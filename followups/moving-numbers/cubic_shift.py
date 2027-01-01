"""Exhibit two meanings of the same decoded triple under unknown offsets."""
from fractions import Fraction as Q
from itertools import product
from four import knots, W, dot


def shifted(a,b,c,h):
    # Artificial cubic with known coefficient scales and arbitrary nuisance slope.
    d = Q(2*a)+Q(b,14)
    t = Q(c,196)+2*d-Q(385*a,196)
    p = [17+13*(x+h)+t*(x+h)**2/512-d*(x+h)**3/1536 for x in knots]
    y = -1536*dot(W[3],p)
    z = 512*dot(W[2],p)
    return a,14*(y-2*a),196*z-392*y+385*a


for a,b,c in product(range(-2,3),repeat=3):
    for h in (Q(1,392),-Q(1,112),Q(1,2500),Q(0)):
        m,n,k = shifted(a,b,c,h)
        assert (m,n,k+(392*m+14*n)*h)==(a,b,c)
print("cubic shift checks",125*4)
assert shifted(1,0,0,Q(1,392))==shifted(1,0,-1,0)==(1,0,-1)
print("a shifted identity product and a different unshifted third answer agree")
