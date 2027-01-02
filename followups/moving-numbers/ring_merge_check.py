"""Check the projection onto two tagged light ancestors in a small system."""
from collections import defaultdict
from itertools import product,combinations
from fractions import Fraction as F


def changes(s,n):
    for j,(x,bits) in enumerate(s):
        for d in (-1,1):
            yield s[:j]+(((x+d)%n,bits),)+s[j+1:],F(1,2)
        for i,(y,other) in enumerate(s[:j]):
            if x==y:
                yield s[:i]+s[i+1:j]+s[j+1:]+((x,bits|other),),F(1)


def gap(s,n):
    return next(x for x,b in s if b&1)-next(x for x,b in s if b&2)


def rates(s,n):
    v=defaultdict(int)
    for u,r in changes(s,n):
        code=-1 if any(b&3==3 for x,b in u) else gap(u,n)%n
        if code!=gap(s,n)%n:
            v[code]+=r
    return v


checks=0
for n in (3,4,5):
    for size in (2,3,4,5):
        for pos in product(range(n),repeat=size):
            s=tuple((p,1<<j) for j,p in enumerate(pos))
            assert rates(s,n)==rates(s[:2],n)
            checks+=1
print("tagged generator comparisons",checks)
