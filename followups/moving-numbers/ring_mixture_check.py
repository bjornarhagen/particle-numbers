"""Re-evaluate the exact collision using the original placement routine."""
from fractions import Fraction as F
from ring_jitter import jitter
from ring_mixture import imitate, weighted, certificate

e=F(3,10)
w=imitate(1,F(1,2),e)
for q in (F(1),F(1,2)):
    x=jitter(0,q,e)
    y=weighted([jitter(1,q,j) for j in (F(0),e,F(1,2))],w)
    assert (x==y)==(q==1)
    print("rate and maximum probability difference",q,float(max(abs(t-u) for t,u in zip(x,y))))
for q,r in ((F(1,2),F(1,2)),(F(1),F(1,4))):
    c,l,h=certificate(q,r)
    for j in range(61):
        for a in (0,1):
            z,_,t=jitter(a,q,j*r/60)
            assert (t+c*z<=h if a else t+c*z>=l)
print("direct bounds and collision checked")
