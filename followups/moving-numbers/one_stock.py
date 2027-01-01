"""A centered three-position stock that detects curvature and admits a direct reader."""
from fractions import Fraction as Q
from math import pi
from itertools import product
from shear_readers import kernel


def stock():
    return [(Q(1,4),Q(1)),(Q(1,2),-Q(1,2)),(Q(1,4),Q(0))]


def pair(a,b,delta=0):
    # First Hamiltonian translation has speed 1+delta*y varying across each lobe.
    ans=[]
    for (m,x),y in product(stock(),(-1,1)):
        u=x+a*(1+delta*y)
        v=y+b*u
        ans.append((m/2,u,v))
    return sum(m*v for m,u,v in ans),sum(float(m*v)*kernel(float(u),2*pi) for m,u,v in ans)


if __name__=="__main__":
    assert sum(m*x for m,x in stock())==0
    assert sum(m*x*x for m,x in stock())==Q(3,8)
    assert sum(m*(-1 if x==-Q(1,2) else 1) for m,x in stock())==0
    vals=[Q(i,4) for i in range(-16,17)]
    changed=0
    for a,b in product(vals,repeat=2):
        p,v=pair(a,b)
        assert p==a*b and abs(v-b)<1e-11
        q,w=pair(a,b,Q(1,2))
        assert q==p
        changed+=int(abs(w-v)>1e-6)
    print("ordinary products identical, readings changed",len(vals)**2,changed)
    print("unit by zero, variable initial speed",pair(1,0,Q(1,2)))
    print("zero by seven",pair(0,7))
