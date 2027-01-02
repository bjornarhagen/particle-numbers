"""Draw both nominal signs explicitly. Check invariant uniform starts."""
from fractions import Fraction as F
from itertools import product
from ring_place import placed
from ring_jitter import jitter
from ring_stop import law

for q,e,a in product((F(1,2),F(1)),(F(1,10),F(1,4),F(1,2)),(0,1)):
    out=[F(0)]*3
    p={0:1-e,-1:e/2,1:e/2}
    for s,b,x,y in product((-1,1),p,p,p):
        row=placed((s+x-b)%5,(2*s+y-b)%5,a,q,False)
        for j,v in enumerate(row):
            out[j]+=v*p[b]*p[x]*p[y]/2
    assert tuple(out)==jitter(a,q,e)
    # Every fixed offset triple permutes the uniform relative placements.
    assert len({((i+1)%5,(j-2)%5) for i,j in product(range(5),repeat=2)})==25
print("12 explicit reflection checks")
