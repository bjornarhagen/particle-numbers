"""Read the probability of producing the identity using two spectators."""
from fractions import Fraction as F
from math import prod,comb
from ring_four_signatures import shortest,point


def table3():
    e,x,y = (point(3,j) for j in range(3))
    return ((e,x,y),(x,(F(1,2),F(1,2),0),y),(y,y,(F(1,6),F(1,3),F(1,2))))


def solve(matrix,b):
    a = [list(map(F,row))+[F(v)] for row,v in zip(matrix,b)]
    n = len(a)
    for j in range(n):
        i = next((i for i in range(j,n) if a[i][j]),None)
        if i is None:
            raise ValueError("singular return matrix")
        a[j],a[i] = a[i],a[j]
        a[j] = [u/a[j][j] for u in a[j]]
        for i in range(n):
            if i!=j:
                a[i] = [u-a[i][j]*v for u,v in zip(a[i],a[j])]
    return tuple(row[-1] for row in a)


def recover(n,read):
    def gap(w):
        m = len(w)
        h = prod(comb(k,2) for k in range(2,m+1))
        return 4*(read(w,(0,),(0,))-read((0,)*m,(0,),(0,)))/h
    p = 2*gap((1,))
    assert p>0
    def unit(w):
        return 1-2*gap(w)/p
    r = range(n)
    g = tuple(tuple(unit((x,y)) for x in r) for y in r)
    return p,g,tuple(tuple(solve(g,[unit((x,y,z)) for z in r]) for y in r) for x in r)


if __name__ == "__main__":
    t,p = table3(),F(2,3)
    q,g,u = recover(len(t),shortest(t,p))
    assert (p,t)==(q,u)
    assert g==tuple(tuple(t[x][y][0] for x in range(3)) for y in range(3))
    print("recovered retention",q,"and all 27 output entries")
