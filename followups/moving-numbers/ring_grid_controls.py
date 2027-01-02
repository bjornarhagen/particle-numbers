"""Symmetry, calibration and the comparison at the extra clock."""
from fractions import Fraction as F
from itertools import product
from ring_grid import GRID,HOLD,grid,launch
from ring_cubic import curve
from ring_scores import control
from ring_stop import law


for q in GRID+(HOLD,):
    for x,y in product(range(5),repeat=2):
        a=launch(q,x,y)
        b=launch(q,-x%5,-y%5)
        assert (a is None)==(b is None)
        if a:
            assert a[0]==b[0] and a[3:]==b[3:]
    for a,k in enumerate(("IIB","IAB")):
        for e in (F(1,4),F(1,2)):
            rows=[curve(a,q,e,x,y) for x,y in product(range(5),repeat=2)]
            assert tuple(sum(c)/25 for c in zip(*rows))==law(5,q,k)
    print("checked all placements",q)
assert all(grid(q)[0][0]<control(q) for q in GRID[:3])
assert launch(HOLD,2,3)[0]>control(HOLD)
