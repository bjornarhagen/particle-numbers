"""Homogeneous arithmetic built from the existing reciprocal elementary driver maps."""
from fractions import Fraction as Q
from itertools import product
from driver_recoil import interact
from packet_shear import blank, express, first


def packet(x):
    return express(x,1)


def times(a,b):
    start=left,right,work=a,b,blank()
    left,work=interact(left,work,"horizontal",1)
    right,work=interact(right,work,"shear",1)
    work,out=interact(work,blank(),"vertical",1)
    right,work=interact(right,work,"shear",-1)
    left,work=interact(left,work,"horizontal",-1)
    assert start==(left,right,work)
    return out


def plus(a,b,sign=1):
    out=blank()
    for driver,s in ((a,1),(b,sign)):
        restored,out=interact(driver,out,"vertical",s)
        assert restored==driver
    return out


def operate(x,y,op):
    n,d=x
    m,e=y
    if op in ("plus","minus"):
        return plus(times(n,e),times(m,d),1 if op=="plus" else -1),times(d,e)
    if op=="times":
        return times(n,m),times(d,e)
    raise ValueError(op)


if __name__=="__main__":
    count=0
    for a,b,d,e in product([-2,0,3],[-1,0,4],[Q(1,10),Q(1),Q(3,2)],[Q(1,3),Q(5,4)]):
        x=(packet(a*d),packet(d))
        y=(packet(b*e),packet(e))
        total=operate(x,y,"plus")
        diff=operate(x,y,"minus")
        n,q=map(first,operate(total,diff,"times"))
        assert q==(d*e)**2 and n/q==a*a-b*b
        count+=1
    print("scaled differences of squares",count)
    for j in (0,2,4,8,10):
        print("squarings and exact denominator exponent in base two",j,-(2**j))
