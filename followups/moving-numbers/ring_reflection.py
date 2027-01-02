"""A reflected ambiguity for every fixed added stock on one copy."""
from itertools import product
from ring_thin import measure

for s,t in product(range(7),repeat=2):
    x=(2,1,t+1,s)
    y=(2,1,t,s+1)
    assert x!=y
    if s!=t:
        assert sorted(x[2:])!=sorted(y[2:])
    def add(w):
        i,a,b,c=w
        return (i+1,a,b+s,c+t)
    assert measure(add(x))==measure(add(y))
print("single-stock reflection controls",49)
