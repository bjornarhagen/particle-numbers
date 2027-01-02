"""How far can the four-particle counterexample be varied?"""
from fractions import Fraction as F
from ring_five_needed import tables, signatures
from ring_hidden_family import associative


def floor(T):
    return min(x for row in T for vector in row for x in vector)


if __name__=="__main__":
    largest = F(2,297)
    for s in (F(1,192),largest,F(1,148)):
        A,B = tables(1,s),tables(8,s)
        low = F(1,18)-33*s/4
        assert B[1][1][5]==low and floor(B)==min(0,low)
        assert floor(A)==0
        assert signatures(A)==signatures(B)
        print("s, X squared at A minus",s,low)
    assert floor(tables(8,F(1,148)))<0
    for t in (F(1),F(3,2),F(8)):
        T = tables(t,largest)
        assert floor(T)==0 and associative(T)
        assert signatures(T)==signatures(tables(1,largest))

    for j in (2,3,10,100):
        t = j**3
        s = F(2,3*(14*t-13))
        A,B = tables(F(1,t),s),tables(t,s)
        assert signatures(A)==signatures(B)
        assert all(floor(T)==0 for T in (A,B))
        assert floor(tables(t+1,s))<0 and floor(tables(F(1,t+1),s))<0
        print("ratio, smaller reading, larger reading",j*j,s/j,s*j)
    assert floor(tables(1,F(1,6)))==0 and floor(tables(1,F(1,5)))<0
