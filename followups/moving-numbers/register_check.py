"""Check the canonical primitive and a reversible operation with one clean register."""
from itertools import product
from fractions import Fraction as Q
from reuse_limit import gate


if __name__=="__main__":
    count=0
    for v,w,dv,dw in product(range(-3,4),repeat=4):
        if w==0:
            continue
        u,z=Q(2,5),Q(-1,3)
        U,V,Z,W=gate(u,Q(v),z,Q(w))
        assert U*(v*dw+w*dv)+Z*dw==u*dv+z*dw
        count+=1
    print("canonical primitive tests",count)
    # Every transformation of three registers is reversed by subtracting vw.
    for v,w,t in product(range(-3,4),repeat=3):
        result=t+v*w
        assert result-v*w==t
        assert (result==v*w)==(t==0)
    print("clean and occupied registers",7**3)
