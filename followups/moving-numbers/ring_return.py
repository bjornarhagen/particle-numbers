"""Finite prefixes and a separate transform at a random deadline."""
from fractions import Fraction as F
from ring_walk import killed
from ring_start import cdf


def together(n,same,q):
    return killed(n,lambda j:[((j+1)%n,1),((j+(-1 if same else 1))%n,1)],
                  lambda j:int(j==0),q)[0]


for n in range(2,14):
    assert together(n,True,0)==together(n,False,0)==n
    for q in (1,3,10):
        assert (together(n,True,q)>together(n,False,q))==(n>2)
for t,sgn in ((2,-1),(15,1)):
    assert sgn*(cdf(5,False,False,t)[0]-cdf(5,True,False,t)[0])>0.01
for t in (1,4,10):
    assert abs(cdf(2,True,False,t)[0]-cdf(2,False,False,t)[0])<1e-12
print("co-located transformed waits, sign change and two-site control verified")
