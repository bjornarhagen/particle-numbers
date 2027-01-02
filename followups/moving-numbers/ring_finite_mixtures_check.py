"""Verify the role of the unit in each first contact under both endpoint tables."""
from fractions import Fraction as F
from ring_positive import table, D
from ring_quadratic_view import mixtures


if __name__=="__main__":
    for w in (0,F(1,12)):
        T = table(3,F(1,24),w)
        for v in [*mixtures(),T[1][1],T[1][2]]:
            assert sum(p*D(T,i,0) for i,p in enumerate(v))==1-v[0]/2
        row = lambda i:[(D(T,i,j),D(T,j,i)) for j in range(10)]
        assert row(1)==row(2)
    print("unit signal and three-particle blindness of the X contrast verified")
