"""Independent count of the labelled triples returning to zero."""
from itertools import product
from ring_two_clocks_table import clocks


if __name__ == "__main__":
    totals = []
    for t in clocks():
        def op(x,y):
            return t[x][y].index(1)
        assert all(op(op(x,y),z)==op(x,op(y,z)) for x,y,z in product(range(9),repeat=3))
        assert all(op(x,y)==op(y,x) for x,y in product(range(9),repeat=2))
        assert all(op(i,0)==i and sorted(op(i,j) for j in range(9))==list(range(9))
                   for i in range(9))
        totals.append(sum(op(op(i,i),i)==0 for i in range(9)))
    assert totals==[3,9]
    print("numbers of types returning the unit after three copies",*totals)
