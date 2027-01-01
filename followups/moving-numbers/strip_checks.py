"""Energy and normalization checks, plus a positive average on a rising edge."""
from fractions import Fraction as Q
from math import sqrt
from itertools import product


def integral(a,b=1):
    return sum(c*b**(i+1)/Q(i+1) for i,c in enumerate(a))


def squared(poly):
    return sum(Q(a*b,i+j+1) for i,a in enumerate(poly) for j,b in enumerate(poly))


if __name__=="__main__":
    pulse=[0,0,16,-32,16]
    derivative=[(j+1)*v for j,v in enumerate(pulse[1:])]
    assert integral(pulse)==Q(8,15)
    assert squared(derivative)==Q(512,105)
    assert squared(pulse)==Q(128,315)
    print("area, carrier and unit sender energies",integral(pulse),squared(pulse),squared(derivative))
    for k in (10,20,50,100):
        w=Q(1,2**k)
        h=64*w*w*(1-2*w)**2
        avg=(integral(pulse,2*w)-integral(pulse,w))/w
        assert h/4<=avg<=h
        print("width 2^-%d, mean/height %.9f"%(k,float(avg/h)))
    # Raw unit vector normalization under perturbations, including clipping.
    for a,b,c in product(range(-4,5),repeat=3):
        y=(a/10,1+b/10,c/10)
        noise=sqrt(sum((t/10)**2 for t in (a,b,c)))
        z=(max(y[0],0),y[1],y[2])
        u=sqrt(sum(t*t for t in z))
        assert sqrt((z[0]/u)**2+(z[1]/u-1)**2+(z[2]/u)**2)<=2*noise+1e-15
    print("729 normalization checks")
