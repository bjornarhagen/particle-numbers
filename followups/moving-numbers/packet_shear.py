"""Exact finite lobe mixtures under the transport characteristics."""
from fractions import Fraction as Q
from itertools import product


# A lobe is (signed mass, horizontal center, vertical center).
# Smooth centered copies give identical first moments under these affine maps.
def first(packet,index=2):
    return sum(z[0]*z[index] for z in packet)


def move(packet,mode,t):
    if mode=="horizontal":
        return [(m,x+t,y) for m,x,y in packet]
    if mode=="vertical":
        return [(m,x,y+t) for m,x,y in packet]
    if mode=="shear":
        return [(m,x,y+t*x) for m,x,y in packet]
    raise ValueError(mode)


def blank():
    return [(Q(1,4),Q(i,8),Q(j,8)) for i,j in product((-1,1),repeat=2)]


def receive(carrier,driver,mode,sign=1):
    # Separate non-overlapping longitudinal lobes pass through in order.
    ans=carrier
    for m,x,y in driver:
        ans=move(ans,mode,sign*m*y)
    return ans


def express(a,k):
    # Always unit mass. Longitudinal lobes and horizontal centers can differ.
    return [(Q(1,3),k,a+2*k),(Q(2,3),-k,a-k)]


if __name__=="__main__":
    labels=[Q(i,2) for i in range(-6,7)]
    words=[express(a,k) for a,k in product(labels,(-2,0,1))]
    count=0
    for a,b in product(words,repeat=2):
        x,y=first(a),first(b)
        left=receive(blank(),a,"horizontal")
        up=receive(blank(),a,"vertical")
        assert first(receive(left,b,"shear"))==x*y
        assert first(receive(up,b,"vertical"))==x+y
        assert first(receive(up,b,"vertical",-1))==x-y
        count+=1
    print("ordered pairs with three operations",count)
    # The input order matters to the physical preparation.
    a,b=express(2,1),express(3,-2)
    wrong=receive(receive(blank(),b,"shear"),a,"horizontal")
    assert first(wrong)==0
    print("reversed encounter order",first(wrong),"target",first(a)*first(b))
