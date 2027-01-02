"""Endpoint bound for designs symmetric in the two light assignments."""
from fractions import Fraction as F
from itertools import product
from ring_cubic import curve
from ring_blend import SETTINGS,test


def gap(q,x,y):
    return curve(0,q,F(1,2),x,y)[2]-curve(1,q,F(1,2),x,y)[2]


for q,c in SETTINGS:
    t,g,n=test(q,c)
    rows=[((gap(q,x,y)+gap(q,y,x))/2,x,y) for x,y in product(range(5),repeat=2)]
    u=max(rows)
    assert max(abs(v) for v,x,y in rows)==u[0]
    assert g<=u[0]
    print(q,"best absolute endpoint gap and positions",float(u[0]),u[1:],
          "achieved fraction",float(g/u[0]))
