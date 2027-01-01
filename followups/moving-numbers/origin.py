"""Dimension of the common-translation invariant bilinear space via rational elimination."""
from fractions import Fraction as Q


def derivatives(d):
    # Differentiate each monomial z^i y^j in the (1,1) direction.
    for i in range(d+1):
        for j in range(d+1):
            col = [Q(0)]*(d+1)**2
            if i:
                col[(i-1)*(d+1)+j]=Q(i)
            if j:
                col[i*(d+1)+j-1]=Q(j)
            yield col


def rank(columns):
    basis={}
    for a in columns:
        for i,v in enumerate(a):
            if not v:
                continue
            if i not in basis:
                basis[i]=[z/v for z in a]
                break
            for k,w in enumerate(basis[i]):
                a[k]-=v*w
    return len(basis)


if __name__ == "__main__":
    for d in range(11):
        n=(d+1)**2
        k=n-rank(derivatives(d))
        assert k==d+1
        print("degree, candidate pairs, invariant dimension",d,n,k)
