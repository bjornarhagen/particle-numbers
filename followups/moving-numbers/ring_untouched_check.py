"""Verify the no-contact channel without eliminating the three labels."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from ring_histogram_clock import untouched,weights
from ring_clock_laws import starts,SCALE
from ring_serial import poisson
from ring_affinity import exp_bracket


@lru_cache(None)
def count(pos,d,k):
    if not k:
        return 1
    idle=3-sum(x==y for i,x in enumerate(pos) for y in pos[:i])
    result=idle*count(pos,d,k-1)
    for j,x in enumerate(pos):
        u=pos[:j]+((x+d[j])%6,)+pos[j+1:]
        result+=count(u,d,k-1)
    return result


for k,X in enumerate(untouched(6,13)):
    for i,j in ((0,0),(1,2),(1,5),(2,4)):
        s=sum(count((0,i,j),d,k) for d in product((-1,1),repeat=3))
        a=F(sum(X[z][x][y] for z,x,y in starts(6,i,j)),8*SCALE)
        assert a<=F(s,8*6**k)<=a+F(k,SCALE)
for m in (42,48,180,198):
    assert weights(F(m),10**22)==poisson(m,10**22)
assert exp_bracket(F(4606,1000))[0]>100
print("52 checks of no-contact probabilities and four integer-mean controls")
