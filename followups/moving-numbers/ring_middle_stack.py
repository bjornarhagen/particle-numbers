"""Moment inversion using repeated copies of one chosen middle label."""
from fractions import Fraction as F
from math import factorial,comb,prod
from itertools import product
from ring_four_signatures import shortest,point
from ring_unit_return import solve


def histories(n):
    return prod(comb(j,2) for j in range(2,n+1))


def compositions(k):
    if k==0:
        yield ()
    for j in range(1,k+1):
        for tail in compositions(k-j):
            yield (j,)+tail


def coefficient(m,sizes):
    # Combine ordered partitions with the same block sizes.
    weight = factorial(sum(sizes))*histories(m)
    weight //= prod(factorial(j) for j in sizes)
    count = m
    for j in sizes:
        count += j
        weight *= histories(j)*comb(count-1,j-1)
    return weight


def special():
    # G has rank one. Donor rows are separated by the column of label 1.
    e,a,b,c = [point(4,i) for i in range(4)]
    aa,ac = (0,F(2,3),0,F(1,3)),(0,0,F(3,4),F(1,4))
    return ((e,a,b,c),(a,aa,b,ac),(b,b,a,a),(c,ac,a,a))


def recover(n,read,z):
    r = range(n)
    fresh = shortest((((1,),),),F(0))
    phi = {}
    for k in range(1,n):
        vec = []
        for x in r:
            obs = 2*(read((x,),(z,)*k,(x,))-fresh((0,),(0,)*k,(0,)))
            for sizes in compositions(k):
                if len(sizes)>1:
                    obs -= coefficient(1,sizes)*prod(phi[i][x] for i in sizes)
            vec.append(obs/coefficient(1,(k,)))
        phi[k] = tuple(vec)
    # Repeated z alone suffices if the crossing response functions span all labels.
    matrix = [[1]*n]
    for k in range(1,n):
        matrix.append([sum(coefficient(2,sizes)*prod(phi[j][u] for j in sizes)
                           for sizes in compositions(k)) for u in r])
    def row(x,y):
        b = [1]+[matrix[k][0]+4*(read((x,y),(z,)*k,(0,))-read((0,0),(z,)*k,(0,)))
                 for k in range(1,n)]
        return solve(matrix,b)
    return tuple(tuple(row(x,y) for y in r) for x in r)


if __name__ == "__main__":
    t = special()
    assert all(t[i][j][0]==int(i==j==0) for i,j in product(range(4),repeat=2))
    for p in (F(1),F(2,3)):
        assert recover(4,shortest(t,p),1)==t
    print("rank-one unit-return matrix, recovered all 64 entries twice")
