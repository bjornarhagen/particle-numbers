"""Check the finite translation identities on a polynomial grid."""
from fractions import Fraction as Q
from math import factorial
from itertools import product


def pair(y,z,d):
    a=[Q((-z)**j,factorial(j)) for j in range(d+1)]
    b=[Q(y**j,factorial(j)) for j in range(d+1)]
    return [sum(a[k-j]*b[j] for j in range(k+1)) for k in range(d+1)]


if __name__ == "__main__":
    d=7
    grid=range(-3,5)
    for y,z,u in product(grid,repeat=3):
        assert pair(y+u,z+u,d)==[Q((y-z)**j,factorial(j)) for j in range(d+1)]
    print("grid for y,z,offset",len(grid)**3,"through degree",d)
    assert (2-1)**3==(3-2)**3 and 2**3-1!=3**3-8
    print("separate powers alone need not be invariant")
