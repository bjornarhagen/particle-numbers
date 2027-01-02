"""Competing exponential races, computed by exact state recursion in the all-at-launch case."""
from fractions import Fraction as F
from functools import lru_cache
from steady_decision import survival


@lru_cache(None)
def early(q,d,held,r):
    if held:
        return early(q,d-1,False,r) if d else F(0)
    if not q:
        return F(0)
    return (r+q*early(q-1,d,True,r))/(q+r)


if __name__=="__main__":
    count=0
    for ratio in (F(1),F(1,2),F(1,100)):
        for n in range(1,41):
            for d in range(n+1):
                assert 1-early(n,d,False,ratio)==survival(n,ratio)/survival(max(0,n-d-1),ratio)
                count+=1
    print("exact early alarm checks",count)
