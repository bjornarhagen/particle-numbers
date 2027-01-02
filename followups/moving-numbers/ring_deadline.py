"""Average over Poisson event order conditional on the two counts."""
from math import comb
from fractions import Fraction as F
from itertools import product


def visits(n,steps):
    counts=[1]+[0]*(n-1)
    x=0
    for step in steps:
        x=(x+step)%n
        counts[x]+=1
    return counts


def survival(counts,r):
    if not r:
        return F(1)
    m=sum(counts)-1
    return F(sum(comb(m-v+r,r) for v in counts),len(counts)*comb(m+r,r))


if __name__=="__main__":
    tested=0
    for n,m in product(range(2,9),range(10)):
        best=visits(n,[1]*m)
        assert max(best)-min(best)<=1
        for steps in product((-1,1),repeat=m):
            c=visits(n,steps)
            for r in range(6):
                cmp=survival(c,r)-survival(best,r)
                assert cmp>=0
                if r==2:
                    assert bool(cmp)==(max(c)-min(c)>1)
                tested+=1
    for n in range(2,8):
        gap=survival(visits(n,[1,-1]),2)-survival(visits(n,[1,1]),2)
        assert gap==(F(1,6*n) if n>2 else 0)
        print("sites, backtrack excess survival",n,gap)
    print("path and probe checks",tested)
