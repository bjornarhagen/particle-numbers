"""Separate a specified bracketing by transport through four sites."""
from fractions import Fraction as F
from itertools import product
from ring_four_signatures import example, shortest
from ring_unit_return import solve


def ordered(n,read):
    r = range(n)
    d = [[2*read((x,),(y,),(x,))-5 for y in r] for x in r]
    p = d[1][0]
    assert p>0
    def m(x,y,z):
        return 4*read((x,y),(z,),(0,))-20-6*d[0][z]
    g = [[2*(1-m(x,y,0)/p) for x in r] for y in r]
    def c(x,y,z):
        dz = read((x,y),(z,),(0,),(0,))-read((0,0),(z,),(0,),(0,))
        dm = m(x,y,z)-m(0,0,z)
        return g[0][z]+2*((27+p)*dm-8*dz)/p-d[0][z]*(g[x][y]-1)
    return tuple(tuple(solve(g,[c(x,y,z) for z in r]) for y in r) for x in r)


if __name__ == "__main__":
    t = example()
    for p in (F(1,3),F(1)):
        assert ordered(3,shortest(t,p))==t
    for x,y,z,q in product(range(3),repeat=4):
        a = sum(t[x][y][u]*t[u][z][q] for u in range(3))
        b = sum(t[x][u][q]*t[y][z][u] for u in range(3))
        if a!=b:
            print("recovered nonassociative entry, two results",x,y,z,q,a,b)
            break
    else:
        raise AssertionError("expected failed associativity")
