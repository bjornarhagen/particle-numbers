"""Independent PMF summation and a Bayes lower bound on ideal bits."""
from fractions import Fraction as F
from math import comb
from ring_hidden_family import family


def mass(p,n,j):
    return comb(n,j)*p**j*(1-p)**(n-j)


def low(p,n,j):
    return sum(mass(p,n,k) for k in range(j))


if __name__=="__main__":
    a,b = [family(s)[3][4][1]/2 for s in (1,0)]
    n,j = 2385,177
    u,v = mass(a,n,j),mass(b,n,j)
    # This prior equalizes the two weighted likelihoods at exactly j.
    assert (v*(1-low(a,n,j))+u*low(b,n,j))/(u+v)>F(1,100)
    # Check nominal risk separately from the endpoint calculation.
    n,q = 2386,F(226,1000)
    x = 1-low(a,n,j+1)+q*mass(a,n,j)
    y = low(b,n,j)+(1-q)*mass(b,n,j)
    assert max(x,y)<F(1,100)
    print("prior lower bound and nominal test passed",float(x),float(y))
