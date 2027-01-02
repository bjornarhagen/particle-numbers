"""Check the unit readings against ordinary products on two unrelated examples."""
from fractions import Fraction as F
from itertools import product
from ring_unit_return import table3,recover
from ring_four_signatures import shortest,point


if __name__ == "__main__":
    for t in (table3(),tuple(tuple(point(4,(x+y)%4) for y in range(4)) for x in range(4))):
        n,p = len(t),F(3,5)
        r = range(n)
        for x,y,z,k in product(r,repeat=4):
            assert sum(t[x][y][i]*t[i][z][k] for i in r)==sum(t[x][i][k]*t[y][z][i] for i in r)
        read = shortest(t,p)
        for x,y,z in product(r,repeat=3):
            g = sum(t[x][y][i]*t[i][z][0] for i in r)
            assert 4*(read((x,y,z),(0,),(0,))-read((0,0,0),(0,),(0,)))==3*p*(1-g)/2
        assert recover(n,read)[2] == t
    print("two associative examples, all ordered triple returns and both tables checked")
