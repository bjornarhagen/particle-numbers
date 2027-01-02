"""Recover the special direction from products in the original particle basis."""
from fractions import Fraction as F
from ring_positive import table
from ring_quadratic_view import mixtures


def raw(T,x,y):
    return tuple(sum(x[i]*y[j]*T[i][j][k] for i in range(10) for j in range(10))
                 for k in range(10))


if __name__=="__main__":
    a,b = mixtures()
    P = tuple((x-y)*F(7,24) for x,y in zip(a,b))
    assert P[0]==-F(1,144)
    T = table(3,F(1,24),F(1,12))
    rows = []
    for i in (1,4):
        for j in (i+1,i+2):
            rows.append([int(k==i)-int(k==j) for k in range(10)])
    for i,x in enumerate(rows):
        for j,y in enumerate(rows):
            s = 2 if i==j else int(i//2==j//2)
            assert raw(T,x,y)==tuple(s*p for p in P)
        assert not any(raw(T,x,P))
    assert not any(raw(T,P,P))
    print("two orthogonal blocks of Gram matrix [[2,1],[1,2]] and annihilator checked")
