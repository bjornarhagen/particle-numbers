"""Match moments against direct placement averages and perturb each frequency."""
from fractions import Fraction as F
from ring_jitter import jitter
from ring_two_clocks import recover

qs=F(1,2),F(1),F(2)
for q in (*qs,F(1,3),F(4)):
    for a in (0,1):
        laws=[jitter(a,q,F(j,4)) for j in range(5)]
        for u,v,w,x,y in zip(*laws):
            assert u+6*w+y==4*v+4*x
base=[jitter(0,q,F(1,2))[0] for q in qs]
start=recover(qs,base)
assert start==[F(1,2),F(1,4),F(1,8)]
for j in range(3):
    z=base.copy()
    z[j]+=F(1,10**6)
    diff=max(abs(a-b) for a,b in zip(start,recover(qs,z)))
    print("clock, largest raw moment error for 1 ppm absolute",qs[j],float(diff))
