"""Bound the actual two-loss probabilities by a finite sum over literal paths."""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from ring_packet import edges
from ring_place import placed


@lru_cache(None)
def step(s):
    out=defaultdict(int)
    diag=12
    for t,v,loss in edges(s,5):
        diag-=v
        out[t]+=v
    assert diag>=0
    out[s]+=diag
    return tuple(out.items())


def bracket(a,q):
    # Two initial mirrors. Uniformized at rate six, doubled edge rates.
    dist={tuple(sorted(((a,d%5),(0,2*d%5),(2,0)))):1 for d in (1,-1)}
    v=F(0)
    r=6/(6+q)
    w=(1-r)/2
    for j in range(260):
        v+=w*sum(m for s,m in dist.items() if len(s)==1)
        after=defaultdict(int)
        for s,m in dist.items():
            for t,b in step(s):
                after[t]+=m*b
        dist=after
        w*=r/12
    return v,v+r**260


for q in (F(1,2),F(1)):
    for a in (0,1):
        l,h=bracket(a,q)
        assert l<placed(1,2,a,q,True)[2]<h
        assert h-l<F(1,10**8)
print("four reflected spatial sums bracket second-loss probabilities")
