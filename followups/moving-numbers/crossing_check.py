"""Check the two local inequalities and a larger displacement control."""
from fractions import Fraction as Q
from moments import at
from simple_zero import f, F


for i in range(-100,101):
    u=Q(i,5000)
    s=Q(1,2)+u
    assert abs(at(F,s))<=abs(u)
    assert 0<=1-at(f,s)<=36*u*u
    assert 1-at(f,s)==36*u*u-240*u**4+448*u**6
print("201 positions verified")
assert at(f,Q(3,4))==-Q(27,64)
print("at 3/4 even the leading carrier has reversed sign")
