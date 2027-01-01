"""Independent finite-measure check and exact continuous approximation bounds."""
from fractions import Fraction as Q
from random import Random


def bilinear(u,v,a,b):
    z={}
    for i,x in u.items():
        for j,y in v.items():
            loc=a*i+b*j
            z[loc]=z.get(loc,0)+x*y
    return {i:x for i,x in z.items() if x}


def mean(u):
    return sum(i*x for i,x in u.items())


rng=Random(121)
for _ in range(500):
    a,b=(Q(rng.randint(1,9),rng.randint(1,9)) for j in range(2))
    u,v,w=({i:rng.randint(-2,3) for i in range(-2,3)} for k in range(3))
    left=bilinear(bilinear(u,v,a,b),w,a,b)
    right=bilinear(u,bilinear(v,w,a,b),a,b)
    A,B,C=map(lambda d:sum(d.values()),[u,v,w])
    assert sum(left.values())==sum(right.values())==A*B*C
    assert mean(left)-mean(right)==B*(a*(a-1)*C*mean(u)+b*(1-b)*A*mean(w))
    if a==b==1:
        assert left==right
print("signed atomic first moment and total checks",500)
# Convolve unit uniforms on [0,d] and [0,1]. The difference from the
# uniform on [0,1] consists of two triangles of total area d.
for n in (1,2,4,8,16):
    d=Q(1,2**n)
    cdf=lambda x:(max(0,x)**2-max(0,x-1)**2-max(0,x-d)**2+max(0,x-1-d)**2)/(2*d)
    diff=d-cdf(d)+cdf(1+d)-cdf(1)
    assert diff==d
    print("scale contractions, exact L1 distance",n,str(diff))
