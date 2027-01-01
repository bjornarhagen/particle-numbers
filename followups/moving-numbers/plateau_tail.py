"""Monotone bounds and an equal-coupling control."""
from fractions import Fraction as Q
from flat_error import cost
from position_error import solve
from triples import nodes
from tail import certify


tail6,_ = certify(16,2,unit_carrier=True)
assert tail6 < Q(26,10**6)
for norm,shift in cost():
    assert norm<46*10**8 and shift<270000
d = 1024
err = Q(385,48)*Q(2,15)**2/d**2 + Q(26,10**6)*46*10**8/d**2
motion = Q(270000,10**6)
noise = Q(46*10**8*d**4,10**23)
assert err+motion+noise<Q(44,100)
print("raw sixth-order coefficient",float(tail6))
print("truncation and bias, shift, sample noise",*(float(x) for x in (err,motion,noise)))
pos = [nodes[0]+Q(1,10**12)]+nodes[1:]
x,b = solve(pos,d)
assert x-b>Q(1,2)
print("same coupling original carrier interval",float(x-b),float(x+b))
