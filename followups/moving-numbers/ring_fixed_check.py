"""Arithmetic across different specimens sharing one stock."""
from itertools import product
from blind_comparison import BINARY
from ring_fixed import encode, decode


def mul(x,y):
    return tuple(sum(u*v*BINARY[j][k][r] for j,u in enumerate(x)
                     for k,v in enumerate(y)) for r in range(4))


def flip(x):
    return x[0],x[1],x[3],x[2]


def w(x):
    return x[0]+x[1]+2*(x[2]+x[3])


box=list(product(range(3),repeat=4))
observed={x:decode(encode(x)) for x in box}
for x,y in product(box,repeat=2):
    z=mul(observed[x],observed[y])
    assert z==mul(x,y) and w(z)==w(x)*w(y)
    assert mul(observed[flip(x)],observed[flip(y)])==flip(z)
    assert w(tuple(u+v for u,v in zip(observed[x],observed[y])))==w(x)+w(y)
print("common relabelling, sums and ordered products",len(box)**2)
