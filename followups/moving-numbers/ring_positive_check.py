"""Project each of three heading branches and check the kernel in both inputs."""
from fractions import Fraction as F
from itertools import product
from ring_positive import table


def quotient(v):
    u = v[1]
    return (v[0],v[2]-u,v[3]-u,*(v[i]+u for i in (4,5,6)),*v[7:])


def split(T,i,j):
    a,b,c = [[F(0)]*10 for _ in range(3)]
    for k,x in enumerate(T[i][j]):
        if k!=i and k!=j:
            c[k] = x
        else:
            if k==i:
                a[k] = x/(1+(i==j))
            if k==j:
                b[k] = x/(1+(i==j))
    return a,b,c


if __name__=="__main__":
    A,B = [table(3,F(1,24),w) for w in (0,F(1,12))]
    signs = [0,1,1,1,-1,-1,-1,0,0,0]
    for i,j in product(range(10),repeat=2):
        for a,b in zip(split(A,i,j),split(B,i,j)):
            assert quotient(a)==quotient(b)
    for T in (A,B):
        for t,k in product(range(10),range(3)):
            for pairs in ([(t,i) for i in range(10)],[(i,t) for i in range(10)]):
                rows = [split(T,i,j)[k] for i,j in pairs]
                y = [sum(w*x for w,x in zip(signs,col)) for col in zip(*rows)]
                assert not any(quotient(y))
    assert sum(A[1][1][1:7])!=sum(A[1][2][1:7])
    print("300 branch images and 120 kernel checks, ordinary grouping fails")
