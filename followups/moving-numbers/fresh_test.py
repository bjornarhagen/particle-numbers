"""Sharp probability for a fixed bilinear residual under independent test packets."""
from itertools import product
from fractions import Fraction as Q


def probe(D,x,y):
    return sum(r*a*b for row,a in zip(D,x) for r,b in zip(row,y))


def success(D,K):
    n=len(D)
    cells=list(product(range(K),repeat=n))
    threshold=max(abs(t) for row in D for t in row)
    return Q(sum(4*abs(probe(D,x,y))>=threshold for x,y in product(cells,repeat=2)),len(cells)**2)


if __name__=="__main__":
    for K in (2,3,4):
        assert success(((1,-1),(-1,1)),K)==Q(K-1,K)**2
        print("levels, detection",K,success(((1,-1),(-1,1)),K))
    print("miss after 16 and 17",float(Q(3,4)**16),float(Q(3,4)**17))
