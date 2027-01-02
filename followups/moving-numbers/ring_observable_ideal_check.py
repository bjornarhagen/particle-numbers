"""Independently close the mass row under each individual branch."""
from fractions import Fraction as F
from itertools import product
from ring_four_signatures import donor, point
from ring_observable_ideal import independent, span
from ring_hidden_family import family
from ring_positive import table


def branches(T,p):
    n = range(len(T))
    r = [[1]*len(T)]
    while True:
        rows = r[:]
        for v in r:
            for a in n:
                rows.append([sum(x*y for x,y in zip(v,T[a][i])) for i in n])
                rows.append([v[i]*donor(T,p,i,a) for i in n])
                rows.append([v[a]*donor(T,p,a,i) for i in n])
        s = independent(rows)
        if len(s)==len(r):
            return s
        r = s


if __name__=="__main__":
    for T in (family(0),table(3,F(1,24),F(1,12))):
        r = branches(T,F(2,3))
        _,v,_ = span(T,F(2,3))
        assert len(r)==len(v)==len(independent(r+v))
    # All deterministic commutative associative tables with identity on three names.
    count = 0
    for a,b,c in product(range(3),repeat=3):
        u = [[0,1,2],[1,a,b],[2,b,c]]
        if any(u[u[i][j]][k]!=u[i][u[j][k]] for i,j,k in product(range(3),repeat=3)):
            continue
        T = [[point(3,x) for x in row] for row in u]
        r = branches(T,F(1))
        _,v,_ = span(T)
        assert len(r)==len(v)==len(independent(r+v))
        count += 1
    print("two stochastic tables and",count,"three-name monoids checked")
