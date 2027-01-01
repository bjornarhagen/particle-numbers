"""Regression checks for what our instruments can and cannot certify."""
from itertools import product, permutations
from weight_cost import SIX, WEIGHTS
from three_readings import check


def fails(T,w):
    E=T[0]
    def read(x):
        return sum(a*b for a,b in zip(w,x))
    return [(i,j) for i,j in product(range(4),repeat=2)
            if read(T[i][j])!=read(E[i])*read(E[j])]


if __name__=="__main__":
    w=WEIGHTS[0]
    assert not fails(SIX,w)
    mutations=0
    for i,j,k in product(range(1,4),range(1,4),range(4)):
        T=[[list(z) for z in row] for row in SIX]
        T[i][j][k]+=1
        assert fails(T,w)==[(i,j)]
        mutations+=1
    same=0
    for order in permutations((1,2,3)):
        idx=(0,)+order
        T=tuple(tuple(tuple(SIX[i][j][k] for k in idx) for j in idx) for i in idx)
        rows=tuple(tuple(row[i] for i in idx) for row in WEIGHTS)
        check(T,rows)
        assert not fails(T,rows[0])
        same+=not fails(T,w)
    print("mutations caught, permutations, correct without transport",mutations,6,same)
