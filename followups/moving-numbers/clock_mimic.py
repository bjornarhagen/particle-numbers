"""A mixture of observation clocks and its indistinguishable fixed-clock pair."""
from fractions import Fraction as F
from itertools import product


def law(r,q):
    u=F(3)*r/((q+1)*(q+r)*(q+3))
    return u,q*u,1-(q+1)*u


def mix(r,policy,scale=1):
    assert sum(p for p,q in policy)==1
    return tuple(sum(p*law(r,scale*q)[j] for p,q in policy) for j in range(3))


def fixed_match(hist):
    u,v,w=hist
    q=v/u
    p=u+v
    r=p*q*(q+3)/(3-p*(q+3))
    return r,q


def tests():
    for r,a,b,c in product(range(1,8),range(1,11),range(1,11),range(1,11)):
        if a<b:
            yield F(r,3),((F(c,11),F(a,4)),(F(11-c,11),F(b,4)))


if __name__=="__main__":
    count=0
    for r,policy in tests():
        h=mix(r,policy)
        t,q=fixed_match(h)
        assert law(t,q)==h and t<r
        assert policy[0][1]<q<policy[1][1]
        count+=1
    print("exact mimics",count)
    h=mix(1,((F(1,2),1),(F(1,2),3)))
    print("histogram, effective r and q",*h,*fixed_match(h))
