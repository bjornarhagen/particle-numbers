"""Construct the coefficient rows by listing ordered parents. Check the reflected responses."""
from itertools import permutations,product
from fractions import Fraction as F
from ring_placed_rules import WORDS
from ring_finite_rules import R,S,V,finite,matrix,determinant


def row(w,r,s,v):
    z = [0]*4
    for i,j in permutations(range(3),2):
        c = v if abs(i-j)==2 else s if i==1 else r
        z[("II","AA","IA","AI").index(w[i]+w[j])] += c
    return tuple(z)


if __name__ == "__main__":
    for k in ((R,S,V),(1,2,3),(-3,6,1)):
        assert tuple(row(w,*k) for w in WORDS) == matrix(*k)
    # Homogeneous degree four. Check the symbolic determinant by interpolation.
    for r,s in product(range(5),repeat=2):
        v = 1
        assert determinant(matrix(r,s,v))==4*(r-s)*(r+s-2*v)*(r+s+v)**2
    for i,j in ((0,1),(1,0),(0,2)):
        assert finite((i,j))==finite((2-i,2-j))
    print("independent parent list, polynomial determinant and reflections verified")
