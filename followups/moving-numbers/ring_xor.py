"""The label can survive aggregation even when the final weight cannot."""
from itertools import product
from functools import lru_cache
from blind_comparison import BINARY


def step(x,r,s):
    assert x[r]>0 and x[s]>int(r==s)
    return tuple(x[k]-(k==r)-(k==s)+BINARY[r][s][k] for k in range(4))


def height(x):
    i,a,b,c=x
    return i+a+3*(b+c)


def weight(x):
    return height(x)-x[2]-x[3]


@lru_cache(None)
def ends(x):
    if sum(x)<=1:
        return frozenset([x])
    output=set()
    for r,s in product(range(4),repeat=2):
        if min(x[r],x[s]-int(r==s))<=0:
            continue
        y=step(x,r,s)
        assert height(y)==height(x)-1 and weight(y)<=weight(x)
        output.update(ends(y))
    return frozenset(output)


if __name__=="__main__":
    cases=0
    for x in product(range(6),repeat=4):
        i,a,b,c=x
        z=ends(x)
        if b+c:
            assert {weight(t) for t in z}=={2}
        elif i+a:
            assert z==frozenset([(1-a%2,a%2,0,0)])
        else:
            assert z=={x}
        cases+=1
    print("all terminal multisets",cases)
    for a in (0,1):
        x=1-a,a,1,0
        print("contact orders for A count",a,step(x,a,2),step(x,2,a))
