"""Independent state recursion on ready nodes in the gate tree, rates one."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from order_time import cdf, mean


def direct(n):
    @lru_cache(None)
    def rec(mask):
        if mask&2:
            return F(0)
        enabled=[j for j in range(1,2*n) if not (mask>>j)&1 and
                 (j>=n or (mask>>(2*j))&3==3)]
        return (1+sum(rec(mask|(1<<j)) for j in enabled))/len(enabled)
    for word in product((0,1),repeat=n):
        start=sum((1-v)<<(n+i) for i,v in enumerate(word))
        assert rec(start)==mean(cdf(word))
    return rec.cache_info().currsize


if __name__=="__main__":
    print("direct state totals",[(n,direct(n)) for n in (2,4,8)])
