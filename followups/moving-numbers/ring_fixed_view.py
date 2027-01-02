"""Simultaneous arithmetic on the maximal common quotient, including particle count."""
from fractions import Fraction as F
from itertools import product
from ring_positive import table
from ring_eight_readings import basis, readings
from ring_quadratic_view import view, multiply, average


def read(i):
    lam = (1 if i==0 else F(1,24) if i<=6 else -F(1,12) if i<=8 else 0)
    v = int(i==7)-int(i==8)
    return (1,lam,v,*view(i))


def times(x,y):
    n,l,v,*a = x
    m,k,w,*b = y
    return (n*m,l*k,l*w+k*v,*multiply(a,b))


if __name__=="__main__":
    names = range(10)
    rows = list(zip(*(read(i) for i in names)))
    assert len(basis(rows))==9
    for w in (0,F(1,24),F(1,12)):
        t = table(3,F(1,24),w)
        assert len(basis(rows+readings(t)))==9
        for i,j in product(names,repeat=2):
            assert average(t[i][j],read)==times(read(i),read(j))
        print("w, rank of arithmetic together with observations",w,len(basis(rows+readings(t))))
