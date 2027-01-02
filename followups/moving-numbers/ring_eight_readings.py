"""Exact ranks of weight tests for one unknown mixture in the ten-name table."""
from fractions import Fraction as F
from ring_positive import table, D


def basis(matrix):
    keep = []
    pivots = {}
    for j,v in enumerate(matrix):
        v = list(map(F,v))
        for i,u in pivots.items():
            v = [x-v[i]*a for x,a in zip(v,u)]
        if any(v):
            i = next(i for i,x in enumerate(v) if x)
            pivots[i] = [x/v[i] for x in v]
            keep.append(j)
    return keep


def readings(T):
    n = range(len(T))
    return ([[1]*len(T)]
            +[[D(T,i,j) for i in n] for j in n]
            +[[D(T,j,i) for i in n] for j in n]
            +[[T[j][i][0] for i in n] for j in n])


if __name__=="__main__":
    for w in (0,F(1,12)):
        t = table(3,F(1,24),w)
        r = readings(t)
        assert len(basis(r[:21]))==5 and len(basis(r))==9
        print("w, independent row indices",w,basis(r))
        assert all(sum(row[1:4])==sum(row[4:7]) for row in r)
        print("same name vs neighbor unit returns",t[1][1][0],t[1][2][0])
    assert readings(table(3,F(1,24),0))==readings(table(3,F(1,24),F(1,12)))
