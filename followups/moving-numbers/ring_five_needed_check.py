"""Independent test through the named four-particle signatures and five histories."""
from fractions import Fraction as F
from itertools import product
from ring_four_signatures import donor, averages, shortest
from ring_five_needed import tables
from ring_support_test import recover


if __name__=="__main__":
    A,B = tables(1),tables(8)
    supports = recover(A)
    assert supports==recover(B) and supports[(0,1,2)]==(0,1,2)
    I = range(10)
    for i,j,k in product(I,repeat=3):
        assert donor(A,1,i,j)==donor(B,1,i,j)
        assert averages(A,1,i,j,k)==averages(B,1,i,j,k)
    print("1000 triples, both directed signatures agree",supports)
    for p in (F(0),F(1,3),F(1)):
        out = []
        for T in (A,B):
            read = shortest(T,p)
            out.append(4*read([0],[1,1,1],[0]))
            read.clear()
        assert out==[984+9*p*t/192**3 for t in (1,8)]
        assert out[1]-out[0]==63*p/192**3
        print("retention, measured gap",p,out[1]-out[0])
