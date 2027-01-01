"""Linear pair checks for a decoder whose carrier identity is hidden."""
from fractions import Fraction as Q
from itertools import combinations


def rank(rows):
    basis={}
    for row in rows:
        v=list(map(Q,row))
        for i,t in enumerate(v):
            if not t:
                continue
            if i not in basis:
                basis[i]=[x/t for x in v]
                break
            for j,x in enumerate(basis[i]):
                v[j]-=x*t
    return len(basis)


def consistent(rows):
    return rank(rows)==rank([list(r)+[1] for r in rows])


if __name__=="__main__":
    a,b,c=(1,Q(1,2),1),(1,1,Q(1,2)),(Q(2,3),Q(1,2),Q(1,2))
    for pair in combinations((a,b,c),2):
        assert consistent(pair)
        print("compatible",pair)
    assert not consistent((a,b,c))
    assert not consistent([a,[2*v for v in a]])
    print("three-way linear test fails, unknown gain pair fails")
