"""Check the upper witness with direct site errors. Use rational tangents below."""
from fractions import Fraction as F
from ring_jitter import jitter
from ring_threshold import LIMITS,witness
from ring_mixture import weighted


def polynomial(a,q,r,k):
    # Restricted cubic in s=e/r from four direct evaluations.
    data=[]
    for j in range(4):
        x,_,y=jitter(a,q,r*j/3)
        data.append(y+k*x)
    d,t,u,v=data
    b=F(9,2)*(4*u-5*t+2*d-v)
    h=F(9,2)*(v-3*u+3*t-d)
    return d,v-d-h-b,b,h


for q,t in LIMITS:
    r=F(t+1,10**12)
    e,w=witness(q,r)
    assert weighted([jitter(1,q,z) for z in (F(0),e,r)],w)==jitter(0,q,e)
    r=F(t,10**12)
    x,y=jitter(1,q,F(0)),jitter(1,q,r)
    k=(y[2]-x[2])/(x[0]-y[0])
    base,b,c,d=polynomial(1,q,r,k)
    # Score minus base = s(s-1) [d s - b].
    assert b+c+d==0 and min(-b,d-b)>=0
    a,b,c,d=polynomial(0,q,r,k)
    assert min(c,c+3*d)>0
    z=e/r
    gap=a-base+z*(b+z*(c+z*d))
    slope=b+2*c*z+3*d*z*z
    # Second derivative bounded below by twice min(c,c+3d).
    assert 4*gap*min(c,c+3*d)>slope*slope
    print(q,"independent quadratic lower bound",float(gap-slope*slope/(4*min(c,c+3*d))))
