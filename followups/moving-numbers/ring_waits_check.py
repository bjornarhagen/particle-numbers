"""Keep species, absolute coordinates, reaction order and deferred headings."""
from functools import lru_cache
from fractions import Fraction as F
from ring_headings import transitions
from ring_waits import gap_steps,windows


@lru_cache(None)
def count(s,k):
    if len(s)==1:
        return 24**k
    if not k:
        return 0
    total=0
    unused=24
    for t,w,z in transitions(s,6):
        total+=w*count(t,k-1)
        unused-=w
    assert unused>=0
    return total+unused*count(s,k-1)


for d in (0,1,2,3):
    a,b=[tuple((t,j,0) for j in (0,d,3)) for t in (0,1)]
    for k,(x,y) in enumerate(gap_steps(6,d,11)):
        assert F(count(a,k)-count(b,k),24**k)==F(x,y)
print("labelled conditional comparisons",44)
for t,lo,hi in windows():
    assert lo>F(96,100000) if t==8 else hi<-F(22,10000)
    if t==32:
        assert hi<-F(116,10000)
