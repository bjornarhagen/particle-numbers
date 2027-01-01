"""Exact autonomous ratio reset, with conjugate return and inverse."""
from fractions import Fraction as Q
from itertools import product


def rational(n,z,q,r,A):
    m=1+(A-1)*z
    a=m/A
    b=m*m/A
    return n/a,z/a,a*q,b*r+(A-1)*n*a*q


if __name__=="__main__":
    zero=(Q(1),Q(0),Q(1),Q(1))
    assert rational(*rational(*zero,Q(4)),Q(1,4))==zero
    count=0
    for d in (Q(1,100),Q(1,10),Q(1,3),Q(1,2),Q(3,4)):
        A=1+1/d
        for j,x,q,r in product(range(19),range(-2,3),[Q(0),Q(3,5)],[Q(0),Q(-2,7)]):
            z=d*d+(1-d*d)*j/18
            u=(x*z,z,q,r)
            v=rational(*u,A)
            assert d<=v[1]<=1 and v[0]/v[1]==x
            assert rational(*v,1/A)==u
            count+=1
        assert rational(0,d*d,0,0,A)[1]==d
        assert rational(0,d*d,0,0,A-Q(1,100))[1]<d
        print("floor, gain at unit scale",d,rational(0,Q(1),0,Q(1),A)[3])
    print("exact inverse tests",count)
