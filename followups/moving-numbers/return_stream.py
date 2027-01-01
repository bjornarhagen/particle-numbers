"""Three straight lines cross one oscillator. Measure all roots over the lifetime of a port."""
from math import cos, pi, sin, floor, ceil, asin
from fractions import Fraction as Q
from itertools import product
from driver_recoil import interact
from packet_shear import express, blank, first


def bounds(role):
    if role=="out":
        return 1.,2.
    return (.45 if role=="a" else .75),.21


def roots(role,mask=True):
    offset,slope=bounds(role)
    # Beyond this interval, the moving line lies outside all possible encounters.
    lo,hi=(-1.1-offset)/slope,(1.1-offset)/slope
    # The only extrema of the separation have sin(theta)=-slope.
    cuts=[lo,hi]
    if slope<1:
        for k in range(floor(lo/(2*pi))-1,ceil(hi/(2*pi))+1):
            for a in (-asin(slope),pi+asin(slope)):
                t=a+2*pi*k
                if lo<t<hi:
                    cuts.append(t)
    f=lambda t:cos(t)-offset-slope*t
    out=[]
    for l,r in zip(sorted(cuts),sorted(cuts)[1:]):
        assert abs(f(l))>.0125 and abs(f(r))>.0125
        if f(l)*f(r)>0:
            continue
        for _ in range(54):
            t=(l+r)/2
            if f(l)*f(t)>0:
                l=t
            else:
                r=t
        if role!="out" and mask and cos(t)<=.025:
            continue
        assert role=="out" or not mask or cos(t)>.075
        out.append((t,role,1 if role=="out" or -sin(t)>slope else -1))
    return out


def process(a,b,work,order):
    left=express(a,1)
    right=express(b,-1)
    output=blank()
    originals=(left,right,work)
    for t,role,sign in order:
        if role=="a":
            left,work=interact(left,work,"horizontal",sign)
        if role=="b":
            right,work=interact(right,work,"shear",sign)
        if role=="out":
            work,output=interact(work,output,"vertical",sign)
    return output,work,(left,right,work)==originals


if __name__=="__main__":
    for mask in (True,False):
        order=sorted(q for k in ("a","b","out") for q in roots(k,mask))
        print("mask",mask,[(round(t,5),k,s) for t,k,s in order])
        if not mask:
            answer,work,ok=process(2,3,blank(),order)
            print("single isolated use without mask",first(answer),first(work),ok)
            assert not ok
            continue
        assert [(k,s) for t,k,s in order]==[("a",1),("b",1),("out",1),("b",-1),("a",-1)]
        state=blank()
        count=0
        for x,y in product(range(-5,6),repeat=2):
            a,b=Q(x,3),Q(y,2)
            result,state,ok=process(a,b,state,order)
            assert ok and first(result)==a*b and state==blank()
            count+=1
        print("consecutive products",count)
