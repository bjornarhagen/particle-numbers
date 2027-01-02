"""Recover signs from an actual mixed packet after separate measurements."""
from itertools import product
from fractions import Fraction as F
from ring_triple_stock import observe_packet
from ring_pooled import coefficients


for r in range(3,9):
    k=coefficients(r)
    for d in ([1]*r,list(range(1,r+1))):
        observed=set()
        for signs in product((-1,1),repeat=r-1):
            b=c=0
            for m,q,s in zip(d,k,(1,)+signs):
                if s==1:
                    b+=m*q
                else:
                    c+=m*q
            w,_,f,_=observe_packet((0,0,b,c))
            h=w//2
            gap=h*h+8*f/(h-2)
            assert gap==(b-c)**2
            observed.add(gap)
        assert len(observed)==2**(r-1)
    assert (sum(k)-1)//2+1<2**(r-1)
    print("joint packets and one-less bound",r)
