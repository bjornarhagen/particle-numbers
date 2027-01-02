"""Check pointwise postcontact heading domination from the inherited table."""
from itertools import product
from fractions import Fraction as F
from ring_headings import reaction


for d,e in product((-1,1),repeat=2):
    rows=[]
    for x in (0,1):
        out={-1:0,1:0}
        for z,r in reaction(x,d,x,e,1):
            (k,v),=z
            assert k==0
            for t in (v,v) if v else (-1,1):
                out[t]+=F(r,8)
        rows.append(out)
    assert all(rows[1][j]>=rows[0][j]/2 for j in (-1,1))
    print("input directions and II, AA transition",d,e,rows)
