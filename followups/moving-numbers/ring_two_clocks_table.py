"""One nine-position clock versus two independent three-position clocks."""
from fractions import Fraction as F
from itertools import product
from ring_four_signatures import point, donor, averages, shortest


def clocks():
    names = [(0,0),(1,0),(0,1),(1,1),(1,2),(2,1),(2,2),(0,2),(2,0)]
    def add(x,y):
        return names.index(tuple((v+w)%3 for v,w in zip(names[x],names[y])))
    return tuple(tuple(tuple(point(9,fn(x,y)) for y in range(9)) for x in range(9))
                 for fn in (lambda x,y:(x+y)%9,add))


if __name__ == "__main__":
    a,b = clocks()
    p = F(2,3)
    for x,y,z in product(range(9),repeat=3):
        assert donor(a,p,x,y)==donor(b,p,x,y)
        assert averages(a,p,x,y,z)==averages(b,p,x,y,z)
        assert a[x][y][0]==b[x][y][0]==int((x+y)%9==0)
    s = ((1,1,1),(0,),(0,))
    diff = shortest(a,p)(*s)-shortest(b,p)(*s)
    assert diff==3*p/8
    print("all four-light signatures match, scaled sixth derivative gap",diff)
