"""Noisy meeting law, tested exactly on signed finite measures."""
from fractions import Fraction as Q
from random import Random


def mul(*args):
    z={Q(0):1}
    for v in args:
        nxt={}
        for i,x in z.items():
            for j,y in v.items():
                nxt[i+j]=nxt.get(i+j,0)+x*y
        z={i:x for i,x in nxt.items() if x}
    return z


def dil(f,s):
    return {s*k:x for k,x in f.items()}


r=Random(122)
for _ in range(128):
    f,g,h=[{i:r.randint(-2,3) for i in (-1,0,1)} for j in range(3)]
    a,b=(Q(r.randint(1,4),3) for j in (1,2))
    K={-1:Q(1,4),0:Q(1,4),1:Q(1,2)}
    C=lambda u,v:mul(K,dil(u,a),dil(v,b))
    left=C(C(f,g),h)
    right=C(f,C(g,h))
    assert left==mul(K,dil(K,a),dil(f,a*a),dil(g,a*b),dil(h,b))
    assert right==mul(K,dil(K,b),dil(f,a),dil(g,a*b),dil(h,b*b))
    assert sum(left.values())==sum(right.values())==sum(f.values())*sum(g.values())*sum(h.values())
print("signed input triples with an asymmetric spread",128)
# K made of two equal atoms one unit apart. At angular frequency pi
# convolution with K erases the entire reading for arbitrary integrable data.
for j in range(8):
    assert (-1)**j+(-1)**(j+1)==0
print("unit shift, alternating sign cancellation",8)
