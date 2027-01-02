"""Test the trace and coordinate identities in positive and sparse examples."""
from fractions import Fraction as F
from ring_hidden_family import family
from ring_positive import table
from ring_observable_ideal import span, dot


def D(T,i,j):
    return F(T[i][j][i])/(1+(i==j))


def test(T, U):
    n = range(len(T))
    V = span(T)[1]
    assert len(V) == len(n)-1
    h = next([x-y for x,y in zip(T[i][j], U[i][j])]
             for i in n for j in n if T[i][j] != U[i][j])
    assert all(dot(v,h)==0 for v in V)
    b = [D(T,i,i) for i in n]
    rows = [tuple(D(T,i,j) for j in n) for i in n]
    for row in set(rows):
        y = [h[i] if rows[i]==row else 0 for i in n]
        assert all(dot(v,y)==0 for v in V)
        assert dot(y,b)==0
    assert all(sum(h[j]*T[i][j][i] for j in n)==b[i]*h[i] for i in n)
    assert sum(h[j]*T[i][j][i] for i in n for j in n)==0
    assert all(sum(h[i]*h[j]*T[i][j][k] for i in n for j in n)==0 for k in n)
    print("names, visible rank, nonzero coordinates",len(n),len(V),sum(x!=0 for x in h))


if __name__ == "__main__":
    test(family(0),family(1))
    test(*(table(3,F(1,24),w) for w in (0,F(1,12))))
