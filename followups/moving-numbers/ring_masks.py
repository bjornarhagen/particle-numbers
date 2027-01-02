"""Labelled masks rather than binomial counts."""
from itertools import product
from fractions import Fraction as F
from ring_thin import feature, measure

tests=0
for i,a,b,c in product(range(2),repeat=4):
    x=i+1,a,b+1,c+1
    w="I"*(i+1)+"A"*a+"B"*(b+1)+"C"*(c+1)
    weight=i+a+2*(b+c)+5
    s=t=0
    p=F(1,weight)
    for mask in product((0,1),repeat=len(w)):
        z="".join(t for t,m in zip(w,mask) if m)
        if len(z)+z.count("B")+z.count("C")!=4:
            continue
        if len(z)==4:
            tag="LLLL"
        elif len(z)==2:
            tag="BB" if z[0]==z[1] else "BC"
        else:
            tag=z[:2]+"B"
        u,v=feature(tag)
        f=p**len(z)*(1-p)**(len(w)-len(z))
        s+=f*u
        t+=f*v
    assert (s,t)==measure(x)[2:]
    tests+=1
assert feature("IIB")[0]==feature("IAB")[0]==feature("AAB")[0]
assert feature("IIB")[1]+feature("AAB")[1]==2*feature("IAB")[1]
print("labelled retention masks",tests)
