"""Independently enumerate conditional one-particle probabilities with all labels."""
from fractions import Fraction as F
from functools import lru_cache
from ring_headings import transitions
from ring_clock_laws import steps,starts,SCALE


@lru_cache(None)
def count(s,k):
    if len(s)==1:
        return 24**k
    if k==0:
        return 0
    idle=24
    num=0
    for t,w,z in transitions(s,6):
        num+=w*count(t,k-1)
        idle-=w
    return num+idle*count(s,k-1)


checks=0
for label in (0,1):
    for k,X in enumerate(steps(6,label,13)):
        for d,e in ((0,0),(1,2),(1,3),(1,4),(2,4),(3,5)):
            start=((label,0,0),(label,d,0),(label,e,0))
            exact=F(count(start,k),24**k)
            lower=F(sum(X[z][x][y] for z,x,y in starts(6,d,e)),8*SCALE)
            assert 0<=exact-lower<=F(2*k,SCALE)
            checks+=1
print("literal one-particle conditional comparisons",checks)
