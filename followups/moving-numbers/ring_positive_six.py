"""Exhaust the row partition and support patterns in the six-name argument."""
from itertools import combinations
from math import prod, factorial
from ring_middle_stack import coefficient


def partitions(t):
    if not t:
        yield ()
        return
    first,*rest = t
    for groups in partitions(rest):
        yield ((first,),)+groups
        for i,g in enumerate(groups):
            yield groups[:i]+((first,)+g,)+groups[i+1:]


if __name__=="__main__":
    count = 0
    for groups in partitions(list(range(5))):
        count += 1
        k = len(groups)
        assert (2 if k==5 else 3)+max(1,k-1)+1<=7
        for size in (2,3):
            for s in combinations(range(5),size):
                if all(len(set(s)&set(g))!=1 for g in groups):
                    assert sum(set(s)<=set(g) for g in groups)==1
        if sum(len(g)>1 for g in groups)>1 and 5-k>=3:
            assert sorted(map(len,groups))==[2,3]
    assert count==52
    for m in (2,3):
        h = (1,3)[m-2]
        for k in range(1,5):
            assert coefficient(m,(1,)*k)==factorial(k)*h
            assert coefficient(1,(k,))==k*prod(j*(j-1)//2 for j in range(2,k+1))
    print(count,"partitions, mixed support patterns and leading stack coefficients checked")
