"""A common arithmetic can retain more than every available weight path."""
from fractions import Fraction as F
from itertools import product
from ring_hidden_family import family, associative
from ring_four_signatures import point
from ring_observable_ideal import span
from ring_eight_readings import basis


def extend(s):
    a = family(s)
    def row(i,j):
        if max(i,j)<5:
            return a[i][j]+(0,0,0)
        return point(8,7 if min(i,j)>=5 else max(i,j))
    return [[row(i,j) for j in range(8)] for i in range(8)]


if __name__=="__main__":
    t,u = extend(0),extend(1)
    for v in (t,u):
        assert associative(v)
        _,rows,r = span(v)
        assert len(rows)==6
        assert all(z[1]==z[2] and z[5]==z[6] for z in rows)
    changes = [[x-y for x,y in zip(a,b)] for p,q in zip(t,u) for a,b in zip(p,q)]
    assert len(basis(changes))==1
    assert all(all(row[i]==0 for i in (0,3,4,5,6,7)) for row in changes)
    print("eight names, seven common arithmetic coordinates, six visible")
