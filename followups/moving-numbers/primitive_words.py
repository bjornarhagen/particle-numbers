"""Read the relation from a primitive period and compare exact word counts."""
from itertools import product
from math import gcd


def root(w):
    return next(w[:k] for k in range(1,len(w)+1) if w[:k]*(len(w)//k)==w)


if __name__=="__main__":
    roots={n:["".join(w) for w in product("LR",repeat=n)] for n in range(1,8)}
    for i,j in product(roots,repeat=2):
        count=sum(root(x)==root(y) for x in roots[i] for y in roots[j])
        assert count==2**gcd(i,j)
    print("49 ordered length pairs. At 4 and 6",2**gcd(4,6))
