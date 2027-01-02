"""Use the literal generator for small packets with both probes."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from ring_packet import counts,diff,signals
from ring_headings import spatial
from ring_probes import recover


for n in (3,4):
    read=spatial(n)
    for m in range(3):
        for s in combinations_with_replacement("IABC",m):
            w="".join(s)
            u,v=w+"IB",w+"AC"
            weight=sum(1+(t in "BC") for t in u)
            rate=-n*read(u,1)[0]
            assert read(u,1)==read(v,1)
            ds,dj=signals(diff(read(v,5),read(u,5)))
            assert tuple(counts(w))==recover(weight,rate,n*n*ds,n*n*dj)
    print("literal inverse passed at",n)
    read.clear()
