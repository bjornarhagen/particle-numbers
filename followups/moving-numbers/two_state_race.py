"""Solve two-state first-step systems separately for each phase."""
from fractions import Fraction as F
from itertools import product
from mixing_birth import hidden, after


def solve(p,v,q,a,b):
    # Rates a,b when observing the two states. Global reset chooses first with probability p.
    r=v*(1-p)
    s=v*p
    u,w=q+a+r,q+b+s
    det=u*w-r*s
    assert det>0
    x,y=(a*w+b*r)/det,(b*u+a*s)/det
    return x,p*x+(1-p)*y


if __name__=="__main__":
    count=0
    for numerator,v,q in product(range(1,10),(1,3,11,123),(1,2,5,100)):
        p=F(numerator,10)
        assert solve(p,v,q,2,0)[1]==hidden(p,v,q)
        first,mean=solve(F(1,4),v,q,6,2)
        assert (first,mean)==(after(v,q,True),after(v,q,False))
        count+=1
    print("phase pairs",count)
