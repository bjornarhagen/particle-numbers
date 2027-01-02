"""Test reconstruction with exact donor averages on tables without a prescribed unit."""
from fractions import Fraction as F
from itertools import product
from ring_four_signatures import point,donor,averages
from ring_replacement import replace
from ring_uniform_probe import reconstruct


def read(t,p):
    def answer(left,mid,right):
        z,u = mid[0],right[0]
        if len(left)==1:
            assert left==right
            return (10+2*donor(t,p,u,z))/4
        x,y = left
        return (20+6*donor(t,p,u,z)+averages(t,p,x,y,z)[0])/4
    return answer


if __name__ == "__main__":
    p = F(5,7)
    for n in (2,3,4,6):
        def row(i,j):
            r = [1+(i*j+3*(i+j)+z*z)%(n+2) for z in range(n)]
            return tuple(F(v,sum(r)) for v in r)
        t = tuple(tuple(row(i,j) for j in range(n)) for i in range(n))
        for delta in (F(1,50),F(1,2),F(99,100)):
            assert reconstruct(n,delta,read(t,p),read(replace(t,delta),p))==(p,t)
    def alt(z):
        return tuple(tuple(point(3,z if i==j==0 else 0) for j in range(3)) for i in range(3))
    for delta in (F(0),F(1,2),F(1)):
        a,b = [replace(alt(z),delta) for z in (1,2)]
        assert all(donor(a,p,x,y)==donor(b,p,x,y) for x,y in product(range(3),repeat=2))
    print("12 unknown tables/settings and the three-particle obstruction checked")
