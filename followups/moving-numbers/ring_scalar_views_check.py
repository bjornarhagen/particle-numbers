"""Locate the entire invisible space and its square by direct linear algebra."""
from fractions import Fraction as F
from itertools import product
from ring_hidden_family import family
from ring_scalar_views import readings


def rank(matrix):
    a = [list(row) for row in matrix]
    n = 0
    for j in range(len(a[0])):
        i = next((i for i in range(n,len(a)) if a[i][j]),None)
        if i is None:
            continue
        a[n],a[i] = a[i],a[n]
        a[n] = [F(x,a[n][j]) for x in a[n]]
        for i in range(n+1,len(a)):
            a[i] = [x-a[i][j]*y for x,y in zip(a[i],a[n])]
        n += 1
    return n


if __name__ == "__main__":
    w = tuple(readings(F(1,6),F(1,2)))
    assert rank(w)==3
    for s in (0,1,-2):
        t = family(s)
        squares = []
        for i,j in product((1,3),repeat=2):
            squares.append(tuple(t[i][j][k]-t[i+1][j][k]-t[i][j+1][k]+t[i+1][j+1][k]
                                 for k in range(5)))
        assert rank(squares)==int(s!=0)
        assert all(all(sum(a*b for a,b in zip(row,z))==0 for z in w) for row in squares)
        print("s, scalar rank, rank of products in the kernel",s,rank(w),rank(squares))
