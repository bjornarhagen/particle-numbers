"""Finite complex moments, with the common complex phase divided out exactly."""
from math import comb


def polynomial(n,b,k):
    # Twice the coordinates. At pi the phase reduces to (-1)^(i+j)
    # times one common nonzero complex number.
    coeff=[0]*(k+1)
    for i in range(n+1):
        for j in range(n):
            m=(-1)**(i+j)*comb(n,i)*comb(n-1,j)
            u=2*(i+j)-2*n+1
            v=b*u-2*(2*j-n+1)
            for p in range(k+1):
                coeff[p]+=m*comb(k,p)*u**(k-p)*v**p
    return coeff


def product(b,n):
    z=[1]
    for c in [b]*n+[b-2]*(n-1):
        z=[x+y for x,y in zip(z+[0],[0]+[c*a for a in z])]
    return z


if __name__=="__main__":
    for n in range(1,10):
        for b in (-3,0,1,2,7):
            assert all(not any(polynomial(n,b,k)) for k in range(2*n-1))
            q=polynomial(n,b,2*n-1)
            assert q[0] and q==[q[0]*y for y in product(b,n)]
        print(n,"first degree",2*n-1,"full radius",n/2)
