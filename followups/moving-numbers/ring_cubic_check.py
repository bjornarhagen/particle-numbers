"""Reproduce the cubic by direct placement errors at fixed e."""
from fractions import Fraction as F
from itertools import product
from ring_jitter import jitter
from ring_cubic import curve, responses, interval, column, value

checks=0
for q,t in product((F(1,2),F(1)),(0,1)):
    co=column(responses(t,q),0)
    restricted=interval(co,F(1,10),F(3,5))
    for j in range(31):
        e=F(j,30)
        assert curve(t,q,e)==jitter(t,q,e)
        assert value(restricted,e)==jitter(t,q,F(1,10)+e/2)[0]
        checks+=1
print("fixed error and subinterval comparisons",checks)
