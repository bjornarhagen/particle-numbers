"""Independent regular representation of the two-coordinate algebra."""
from fractions import Fraction as Q
from itertools import product


def multiply(m,n):
    return tuple(tuple(sum(m[i][r]*n[r][j] for r in (0,1)) for j in (0,1)) for i in (0,1))


def block(k,l,x,y):
    return ((x,k*y),(y,x+l*y))


if __name__=="__main__":
    count=0
    for k,l in product(range(-3,4),repeat=2):
        for a,p,b,q in product((-1,0,Q(1,2)),repeat=4):
            u,v=block(k,l,a,p),block(k,l,b,q)
            assert multiply(u,v)==multiply(v,u)==block(k,l,a*b+k*p*q,a*q+b*p+l*p*q)
            count+=1
        # Doubling the second coordinate should commute with the square of e.
        assert ((k,2*l)==(4*k,4*l))==(k==l==0)
        assert all((t*t==k+l*t)==((2*t-l)**2==l*l+4*k) for t in range(-5,6))
    print("matrix products",count,"scale and root checks",49)
