"""When is ordinary count the unique nonnegative real arithmetic reading?"""
from fractions import Fraction as F
from itertools import product
from ring_hidden_family import family, associative
from ring_positive import table
from ring_four_signatures import point


def returning(T):
    return tuple(i for i,row in enumerate(T) if any(u[0]>0 for u in row))


def check(T):
    n = range(len(T))
    r = returning(T)
    for i in n:
        if i not in r:
            assert all(not T[i][j][k] for j in n for k in r)
    # Matrix of multiplication by the sum of all names in the quotient.
    assert all(sum(T[i][j][k] for i in n)>0 for j in r for k in r)
    return len(r)==len(T)


def respects(T,x):
    return x[0]==1 and all(
        sum(a*b for a,b in zip(T[i][j],x))==x[i]*x[j]
        for i,j in product(range(len(T)),repeat=2))


def fractional(p):
    e,a,z = [point(3,i) for i in range(3)]
    return ((e,a,z),(a,(p,0,1-p),z),(z,z,z))


if __name__=="__main__":
    for T in (family(0),family(1),table(3,F(1,24),F(1,12))):
        assert check(T)
        print(len(T),"names, only count")
    for j in range(1,11):
        q = F(j,10)
        t = fractional(q*q)
        assert associative(t) and not check(t)
        assert respects(t,(1,q,0)) and respects(t,(1,1,1))
    print("ten alternatives including a=1/2")
