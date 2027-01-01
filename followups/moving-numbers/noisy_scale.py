"""Sharp noise budget for one quadratic scale correction."""
from fractions import Fraction as Q


def limits(d,r):
    a=d*d-r
    b=1+r
    assert 0<a<b
    cap=4*a*b/(a+b)**2
    return (cap-d)/(1+cap),2/(a+b)


def update(n,z,c,e,en,ez):
    h=(1-e)*c*(2-c*z)
    return n*h+en,z*h+ez


if __name__=="__main__":
    d=Q(1,2)
    for r in (Q(0),Q(1,40),Q(1,20)):
        e,c=limits(d,r)
        assert e>0
        for j in range(41):
            z=d*d-r+j*(1-d*d+2*r)/40
            for sign in (-1,1):
                _,q=update(0,z,c,e,0,sign*e)
                assert d<=q<=1
        _,low=update(0,d*d-r,c,e,0,-e)
        _,high=update(0,1/c,c,e,0,e)
        assert (low,high)==(d,1)
        print("raw and final noise, extreme scales",r,e,low,high)
