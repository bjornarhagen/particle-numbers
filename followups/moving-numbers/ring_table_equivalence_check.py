"""Test every pair of deterministic three-name monoids against four-particle signatures."""
from itertools import product, combinations_with_replacement
from fractions import Fraction as F
from ring_four_signatures import point, averages, donor
from ring_table_equivalence import compare


def signature(t,p):
    n = range(3)
    return tuple((donor(t,p,i,j),*averages(t,p,i,j,k)) for i,j,k in product(n,repeat=3))


if __name__=="__main__":
    tables = []
    n = range(3)
    for a,b,c in product(n,repeat=3):
        u = [[0,1,2],[1,a,b],[2,b,c]]
        if all(u[u[i][j]][k]==u[i][u[j][k]] for i,j,k in product(n,repeat=3)):
            tables.append([[point(3,x) for x in row] for row in u])
    count = 0
    for a,b in combinations_with_replacement(tables,2):
        p = F(2,5)
        assert compare(a,b,p)[0]==(signature(a,p)==signature(b,p))==(a==b)
        count += 1
    print(count,"ordered-by-index comparisons with repetition checked")
