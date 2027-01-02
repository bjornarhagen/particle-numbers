"""Average the initial survival derivatives over a fresh, unrecorded fair heavy probe."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from third_reading import signature


def mixture(x):
    i,a,b,c=x
    return tuple(F(y+z,2) for y,z in zip(signature((i,a,b+1,c)),signature((i,a,b,c+1))))


def read_one(w,observed):
    first,second,third=observed
    d=-first
    q=d*d-second
    k=w*(w-1)//2-d
    if q==0:
        return [(int(k-1),int(w-1-k),0,0)]
    answers=[]
    for h in range(2,w//2+1):
        if k%h:
            continue
        i=int(k//h)-2*h+1
        a=w-2*h-i
        if min(i,a)<0:
            continue
        g=i+3*h-2
        r=q/g
        B=r-h*(h-1)//2
        z=h*h-1-4*B
        if z<0 or z> (h-1)**2 or int(z)!=z:
            continue
        gap=isqrt(int(z))
        if gap*gap!=z or (h-1-gap)%2:
            continue
        x=i,a,(h-1+gap)//2,(h-1-gap)//2
        T=q*g+(g-2)*(r+F(9*h-14,2)*B)+2*r*r+z/2
        if T==third+d**3-3*d*q:
            answers.append(x)
    return answers


if __name__=="__main__":
    count=0
    for x in product(range(9),repeat=4):
        i,a,b,c=x
        record=mixture(x)
        assert read_one(i+a+2*(b+c+1),record)==[(i,a,max(b,c),min(b,c))]
        count+=1
    print("unidentified probe recoveries",count)
    for x in ((1,0,0,0),(0,1,0,0),(0,0,2,0),(0,0,1,1)):
        print(x,*mixture(x))
