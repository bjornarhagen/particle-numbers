"""Remove the balancing term without breaking associativity."""
from fractions import Fraction as F
from ring_five_needed import tables, signatures
from ring_hidden_family import associative
from ring_four_signatures import shortest


if __name__=="__main__":
    for s in (F(1,192),F(2,297)):
        A,B = [tables(t,s,False) for t in (1,8)]
        for T in (A,B):
            assert associative(T) and all(min(v)>=0 and sum(v)==1 for r in T for v in r)
        d1,a1 = signatures(A)
        d2,a2 = signatures(B)
        assert d1==d2 and a1!=a2
        read = [shortest(T,F(1)) for T in (A,B)]
        L = [4*f([1,1],[3],[0]) for f in read]
        assert L[1]-L[0]==-91*s/24
        print(s,"unbalanced four-particle gap",L[1]-L[0])
        for f in read:
            f.clear()

    for i in range(1,11):
        s = F(i,48)
        edge = (F(2,3)+13*s)/(14*s)
        for t in (F(1),edge,1/edge,edge+F(1,100),1/(edge+F(1,100))):
            T = tables(t,s)
            ok = all(min(v)>=0 and sum(v)==1 for r in T for v in r)
            assert ok==(s<=F(1,6) and 1/edge<=t<=edge)
    print("50 scale and boundary checks")
