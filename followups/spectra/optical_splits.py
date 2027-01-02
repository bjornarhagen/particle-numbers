"""Feasible splitting interval from independent wavelength boxes."""
import sys
from fractions import Fraction as F
from itertools import permutations
from optical_closure import branches
from optical_infrared import inputs, chosen, fixture
from optical_prediction import synthetic


def allowed(w,eta=F(1,400)):
    d,r = branches(w)
    lo,hi = -1,1
    s = (0,-1,1)
    for i,j in permutations(range(3),2):
        a,b = d[i]-eta*r[i],d[j]+eta*r[j]
        assert min(a,b)>0
        t = a*s[j]-b*s[i]
        if t>0:
            hi = min(hi,(b-a)/t)
        else:
            lo = max(lo,(b-a)/t)
    if lo>hi:
        return None
    assert -1<lo<=hi<1
    return lo,hi


if __name__=="__main__":
    if sys.argv[1:]==["--fits"]:
        name,v,ir = inputs(sys.stdin.buffer.read(2000001))
    else:
        assert len(sys.argv)==1
        name,v,ir = "synthetic",synthetic(),fixture()
    w = chosen(v,ir)
    for n in (2000,1000,400):
        k = allowed(w,F(1,n))
        print(name,"eta",F(1,n),"delta percent",
              "empty" if k is None else " to ".join(f"{float(x)*100:.6f}" for x in k))
