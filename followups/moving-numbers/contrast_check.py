"""Contrast identities from coarse formulas alone. Include a deliberately zero denominator."""
from fractions import Fraction as F
from itertools import product
from solve_rates import decode


def model(i,a,b,c,s,t,k):
    h=b+c
    l=i+a
    w=l+2*h
    d=l*(l-1)//2+h*(l+s*a)
    r=h*(h-1)//2+t*b*c
    g=w-1-s*a+s*(h-1)
    return w,k*d,k*k*(d*d-r*g)


if __name__=="__main__":
    checks=alternate=0
    for a,s,t in product(range(1,21),(F(-9,10),1,2,3,4,5,7,8,9),(-F(2,3),F(3,4))):
        def prepare(delta,p=1):
            return model(delta,a,p,p,s,t,F(2,5))
        k,r,u,l,h,b,bc,choice=decode(prepare(0),prepare(1),prepare(2),lambda j:prepare(j,2))
        assert (k,r,u,l,h,b,bc)==(F(2,5),s,t,a,0,a,0)
        checks+=1
        alternate+=choice
    assert alternate>0
    print("aggregate checks, shifted fourth preparations",checks,alternate)
