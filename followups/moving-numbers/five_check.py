"""Recover signed products by five exact samples of the retained part of the series."""
from fractions import Fraction as Q
from math import factorial
from moments import lin, mul, phi
from triples import dot, inverse, nodes
from relative_series import moments, shape
from five_words import basis, powers


B=basis(4)
W=inverse([[shape(s,k) for k in range(5)] for s in nodes])


def launch5(a,side,n):
    return mul(phi,lin([dot(v,a) for v in B],powers(side,4)),[Q(1,2000000*n)])


def recover(a,b,n):
    e=Q(1,10**12*n)
    lam=e**2/16
    D=moments(launch5(a,-1,n),launch5(b,1,n),4)
    # Both senders receive the extra common amplitude e².
    p=[e**4*sum(shape(s,j)*D[j]*lam**(1+(j+1)//2) for j in range(5)) for s in nodes]
    y=[dot(v,p)*(2000000*n)**2/e**4/lam**(1+(j+1)//2) for j,v in enumerate(W)]
    return tuple(sum(y[k]*Q((-2)**(j-k),factorial(j-k)) for k in range(j+1))
                 for j in range(5))


if __name__=="__main__":
    words=[tuple(int(i==j) for i in range(5)) for j in range(5)]
    for i,a in enumerate(words):
        for j,b in enumerate(words):
            assert recover(a,b,1)==(words[i+j] if i+j<5 else (0,)*5)
    print("25 basis pairs agree with truncated multiplication")
    for a,b in [((0,0,1,0,0),)*2,((1,-1,1,-1,1),(1,1,1,1,1)),
                ((2,-1,0,3,-2),(3,4,0,0,1))]:
        v=recover(a,b,max(map(abs,a+b)))
        assert v==tuple(sum(a[j]*b[i-j] for j in range(i+1)) for i in range(5))
        print(a,b,tuple(map(int,v)))
