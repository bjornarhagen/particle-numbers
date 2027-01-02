"""Check group reduction and regrouping with the actual contact table."""
from itertools import product
from ring_xor import ends,step,weight


def combine(a,b):
    return tuple(i+j for i,j in zip(a,b))


def reduce(x):
    y,=ends(x)
    assert weight(y)==1
    return y


groups=[(l-a,a,0,0) for l in range(1,10) for a in range(l+1)]
for x,y in product(groups,repeat=2):
    pair=combine(reduce(x),reduce(y))
    assert reduce(pair)==reduce(combine(x,y))
    assert weight(pair)==2
print("group pairs",len(groups)**2)
for a in (0,1):
    x=(1-a,a,1,0)
    assert step(x,2,a)==(0,0,1,0)
print("heavy first erases the output light")
