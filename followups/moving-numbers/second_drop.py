"""Joint waiting derivatives for the first two visible drops from all table cells."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt
from one_view import weight
from unforced_weight import transitions, survival, read


@lru_cache(None)
def joint(x,j,s=2,m=1):
    """Derivative in first-drop time j times, and in subsequent wait twice."""
    total=F(0)
    for y,r in transitions(x,s,m):
        hidden=weight(y)==weight(x)
        if j==0:
            if not hidden:
                total+=r*survival(y,2,s,m)
        else:
            total-=r*joint(x,j-1,s,m)
            if hidden:
                total+=r*joint(y,j-1,s,m)
    return total


def observation(x,s=2,m=1):
    return weight(x),survival(x,1,s,m),survival(x,2,s,m),joint(x,0,s,m),joint(x,1,s,m)


def decode(record,s=2,m=1):
    w,p,q,j0,j1=record
    l,h,z=read(w,p,q,s,m)
    assert h>=2
    gap=isqrt(z.numerator)
    assert gap**2==z
    b,c=int((h+gap)/2),int((h-gap)/2)
    base=(int(l),0,b,c)
    if h!=z:
        slope=-(w-2)*(s-m)*(h-z)/2
        a=(j0-joint(base,0,s,m))/slope
    else:
        slope=-(w-2)*(s-m)**2*h*(h-1)/4
        a=(j1-joint(base,1,s,m))/slope
    assert a==int(a) and 0<=a<=l
    return int(l-a),int(a),b,c


if __name__=="__main__":
    checks=exceptional=0
    for s,m in ((2,1),(1,3),(F(3,5),F(9,7))):
        for x in product(range(5),repeat=4):
            i,a,b,c=x
            h=b+c
            if h<2:
                continue
            assert decode(observation(x,s,m),s,m)==(i,a,max(b,c),min(b,c))
            checks+=1
            exceptional+=h==(b-c)**2
    print("joint reconstructions, exceptional branch",checks,exceptional)
    for x in ((1,0,3,1),(0,1,3,1),(1,0,6,3),(0,1,6,3)):
        print(x,*observation(x))
