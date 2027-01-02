"""Count actual ordered strings of probes and hops."""
from itertools import combinations, product
from math import comb
from fractions import Fraction as F
from ring_deadline import survival, visits

checks=0
for n,m,r in product(range(2,7),range(6),range(5)):
    for path in product((-1,1),repeat=m):
        safe=0
        for where in combinations(range(m+r),m):
            x=0
            seen=set()
            hops=iter(path)
            for j in range(m+r):
                if j in where:
                    x=(x+next(hops))%n
                else:
                    seen.add(x)
            safe+=n-len(seen)
        assert F(safe,n*comb(m+r,m))==survival(visits(n,path),r)
        checks+=1
print("explicit interleaving checks",checks)
