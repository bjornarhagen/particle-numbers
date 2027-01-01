"""Compare to the published spin rule and test two different reverse operations."""
from fractions import Fraction as Q
from itertools import product
from spins import add, scale, cross, dot, cell


def spin(a,b,t):
    s = (1+dot(a,b))*Q(1,2)
    def one(x,y):
        return scale(1/(s+t*t),add(add(scale(s,x),scale(t*t,y)),scale(t,cross(x,y))))
    return one(a,b),one(b,a)


def neg(a):
    return scale(-1,a)


unit = [(1,0,0),(0,1,0),(0,0,1),(Q(3,5),Q(4,5),0),
        (Q(-2,3),Q(1,3),Q(-2,3))]
unit += [neg(a) for a in unit]
cases = linked = 0
for a,b,k in product(unit+[(0,0,0),(1,2,-3)],unit+[(0,0,0),(1,2,-3)],[Q(1,48),Q(2,3),Q(-11,4)]):
    u,v = cell(a,b,k)
    assert cell(u,v,-k)==(a,b)
    assert cell(u,neg(b),k)==(a,neg(v))
    assert cell(neg(a),v,k)==(neg(u),b)
    assert dot(u,u)==dot(a,a) and dot(v,v)==dot(b,b)
    c = scale(k/4,cross(add(a,u),add(b,v)))
    assert add(a,c)==u and add(b,c)==v
    cases += 1
    if a in unit and b in unit:
        assert spin(a,neg(b),1/k)==(neg(v),u)
        linked += 1
print("reverse tests, spin-rule comparisons",cases,linked)
