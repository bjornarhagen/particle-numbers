"""Integrate the carrier from its definition and perturb each point individually."""
from fractions import Fraction as Q
from itertools import product
from plateau import shape, row, M, W, points, r


def integral(x,der):
    old = Q(0)
    total = Q(0)
    for end in [r,13*r,14*r,1]:
        stop = min(x,end)
        if stop<=old:
            break
        # Closed five-node Newton-Cotes, exact through degree five.
        total += (stop-old)/90*sum(w*shape(old+(stop-old)*i/4)*(x-old-(stop-old)*i/4)**der
                                  for i,w in enumerate((7,32,12,32,7)))
        old = end
    return total


for choices in product((-1,0,1),repeat=5):
    f = []
    for s,v in zip(points,choices):
        p=s+r*v
        x,y = integral(p,0),integral(p,1)
        assert row(p)==[shape(p),x,y,shape(p)*x**2,x**3]
        f.append(shape(p))
    assert [sum(a*b for a,b in zip(w,f)) for w in W]==[1,0,0,0,0]
print("independent coarse shifts with exact leading profile",3**5)
print("carrier energy",Q(12,16)+2*r*Q(13,35))
