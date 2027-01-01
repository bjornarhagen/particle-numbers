"""Brute force arbitrary small two-level codes without using the capacity formula."""
from itertools import combinations
from completion_order import self_timed
from order_capacity import encode
from weight_cost import WEIGHTS


if __name__=="__main__":
    tests=0
    for t in range(1,6):
        for u in range(t+1,t+5):
            for k in range(1,t+2):
                best=0
                for first in combinations(range(t+1),k):
                    earlier=[(a,t-a) for a in first]
                    space=sum(self_timed(earlier+[(b,u-b)]) for b in range(u+1))
                    best=max(best,k+space)
                assert best==t+1
                tests+=1
    print("small budgets with three varying parameters",tests)
    batch=[]
    for n in range(5,9):
        for z in range(2**n):
            x=encode(n,z,8)
            assert tuple(sum(a*b for a,b in zip(x,r)) for r in WEIGHTS[:3])==(6**n,(-1)**n,2**n)
            batch.append(x)
    assert self_timed(batch)
    print("unambiguous packets",len(batch))
