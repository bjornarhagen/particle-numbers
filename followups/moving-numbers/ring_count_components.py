"""Classify supports of nonnegative scalar readings of a finite particle table."""
from itertools import product
from fractions import Fraction as F
from ring_unique_count import fractional, respects
from ring_hidden_family import associative


def components(T):
    I = range(len(T))
    reach = [{z for row in T[i] for z,p in enumerate(row) if p} for i in I]
    # Associativity makes direct reachability transitive.
    assert all(reach[j]<=reach[i] for i in I for j in reach[i])
    for i in I:
        C = {j for j in reach[i] if i in reach[j]}
        if i!=min(C):
            continue
        if any(T[a][b][z] for a in C for b in C for z in C):
            S = {x for x in I if i in reach[x]}
            yield tuple(sorted(S)),tuple(sorted(C))


def allowed(T,S):
    return 0 in S and all(bool(sum(T[i][j][k] for k in S))==(i in S and j in S)
                          for i,j in product(range(len(T)),repeat=2))


def tensor(T,U):
    I = list(product(range(len(T)),range(len(U))))
    return [[tuple(T[a][b][c]*U[i][j][k] for c,k in I) for b,j in I] for a,i in I]


if __name__=="__main__":
    x,y = F(1,2),F(2,3)
    T = tensor(fractional(x*x),fractional(y*y))
    assert associative(T)
    seen = dict(components(T))
    assert len(seen)==4
    for a in ((1,1,1),(1,x,0)):
        for b in ((1,1,1),(1,y,0)):
            c = tuple(i*j for i in a for j in b)
            S = tuple(i for i,v in enumerate(c) if v)
            assert respects(T,c) and allowed(T,S) and S in seen
            print("support",S,"terminal",seen[S],"value at (a,a)",c[4])
    for bits in product((0,1),repeat=len(T)):
        S = tuple(i for i,z in enumerate(bits) if z)
        assert allowed(T,S)==(S in seen)
