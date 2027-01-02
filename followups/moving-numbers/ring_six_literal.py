"""Literal spatial derivative at several rates against offset blocks."""
from fractions import Fraction as F
from ring_packet import engine, counts, diff, signals, packet
from ring_six import expansion, light

checks=0
for n,v,k in [(5,1,1),(7,2,3)]:
    block=expansion(n)
    read=engine(n,v,k)
    for w in ["BC","ABC","IAB","BBC","IAC","IBB"]:
        i,a,b,c=counts(w)
        y=packet(i+a,0,b+c,0)
        test=diff(read(w,6),read(y,6))
        pred=[0]*7
        for r in (3,4):
            for j,x in enumerate(diff(block(w,r),block(y,r))):
                pred[j]+=x*v**(6-r)*k**r
        assert test==tuple(pred),(w,test,pred)
        checks+=1
    if n==5:
        for w in ("AABC","IABB","IABC"):
            i,a,b,c=counts(w)
            x=diff(read(w,6),read(packet(i+a,0,b,c),6))
            assert x[3]==light(n,2,a)/n**3
            checks+=1
    read.clear()
    block.clear()
print("literal placement comparisons",checks)
# The six-original example includes a disjoint three-plus-two term.
block=expansion(13)
z=diff(block("IAABBC",4),block("IIIBBC",4))
assert z[3]==light(13,3,2)/13**3
block.clear()
print("six-particle light exception at 13 sites",z[3])
