"""Generator powers on a single observable, without detecting jumps."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt
from one_view import weight
from unforced_weight import transitions


@lru_cache(None)
def derivative(x,k,s=2,m=1):
    if k==0:
        return F(weight(x))
    old=derivative(x,k-1,s,m)
    return sum((r*(derivative(y,k-1,s,m)-old) for y,r in transitions(x,s,m)),F(0))


def from_mean(w,d1,d2,d3,d4,s=2,m=1):
    d=-d1
    l=2*d/(w-1)
    h=(w-l)/2
    assert h>=2
    smaller=(l-1)*(w-2)/2
    rate=(d*(d-smaller)-d2)/(w-1)
    mixed=(s*h*(h-1)/2-rate)/(s-m)
    z=h*h-4*mixed
    delta=isqrt(z.numerator)
    assert delta*delta==z
    b,c=int((h+delta)/2),int((h-delta)/2)
    ref=(int(l),0,b,c)
    if h!=z:
        a=(d3-derivative(ref,3,s,m))/(-(w-2)*(s-m)*(h-z)/2)
    else:
        a=(d4-derivative(ref,4,s,m))/(-(w-2)*(s-m)**2*h*(h-1)/4)
    assert int(a)==a and 0<=a<=l
    return int(l-a),int(a),b,c


if __name__=="__main__":
    count=0
    for s,m in ((2,1),(1,3),(F(4,7),F(3,2))):
        for x in product(range(5),repeat=4):
            i,a,b,c=x
            if b+c>=2:
                values=[derivative(x,j,s,m) for j in range(5)]
                assert from_mean(*values,s,m)==(i,a,max(b,c),min(b,c))
                count+=1
    print("decoded from means",count)
    for x in ((1,0,3,1),(0,1,3,1),(1,0,1,1),(0,1,1,1)):
        print(x,*[derivative(x,j) for j in range(5)])
