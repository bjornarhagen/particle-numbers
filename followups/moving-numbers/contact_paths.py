"""Explore every reduction and every forbidden extra cell."""
from functools import lru_cache
from itertools import product
from contact_reduction import allowed, contact, end, cost
from blind_comparison import I, A, B, C, diff, linear, plus


@lru_cache(None)
def paths(x):
    out=set()
    for i,j in sorted(allowed):
        y=contact(x,i,j)
        if y is not None:
            out.update((v,n+1) for v,n in paths(y))
    return out or {(x,0)}


if __name__=="__main__":
    cases=0
    for x in product(range(5),repeat=4):
        if x[3] or min(x[1:3]):
            assert paths(x)=={(end(x),sum(cost(x)))}
            cases+=1
    print("all schedules for seeded starts",cases)
    s=linear(I,I)
    for i,j in sorted(set(product(range(4),repeat=2))-allowed):
        x=tuple(3*n for n in s)
        y=contact(x,i,j)
        assert diff(y)!=0 and end(y)!=C
        print("forbidden",i,j,end(y))
    assert contact(plus(A,B),2,1)==B
