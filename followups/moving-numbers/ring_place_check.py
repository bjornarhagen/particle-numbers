"""Averaging the 25 origins must recover the uniform law."""
from fractions import Fraction as F
from itertools import product
from ring_stop import law
from ring_place import placed

for q in (F(1,5),F(1,2)):
    for a,w in enumerate(("IIB","IAB")):
        for fair in (False,True):
            rows=[placed(x,y,a,q,fair) for x,y in product(range(5),repeat=2)]
            assert tuple(sum(t)/25 for t in zip(*rows))==law(5,q,w)
            for j in range(25):
                x,y=divmod(j,5)
                assert min(rows[j])>0 and sum(rows[j])==1
                if fair:
                    assert rows[j]==placed(-x%5,-y%5,a,q,True)
print("uniform-law and fair-reflection controls passed")
