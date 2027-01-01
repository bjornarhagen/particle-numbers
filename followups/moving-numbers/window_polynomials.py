"""Check the sharp lower bound and the derivative majorants with rational arithmetic."""
from fractions import Fraction as Q
from math import factorial
from moments import lin, mul
from restoration import bounds


def add_power(p):
    return lin([1,1],[p,[Q(0)]+p])


d,v = bounds(18)
p = [Q(1)]
for j in range(1,19):
    assert all(a<=b*factorial(j) for a,b in zip(v[j],p))
    p = add_power(p)
    assert all(a<=b*factorial(j) for a,b in zip(d[j],p))
print("majorant coefficients through order 18")

a,b = [Q(1)],[Q(0),Q(1)]
for q in range(1,90):
    if q%2:
        assert b[1]==(-1)**(q//2)*q
        assert sum(b)==1 and all(c==0 for c in b[::2])
    a,b=b,lin([2,-1],[mul([0,1],b),a])
print("odd polynomial witnesses through degree 89")
