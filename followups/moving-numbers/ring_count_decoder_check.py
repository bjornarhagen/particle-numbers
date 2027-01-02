"""Check the eigenvalue equations and every support on independent examples."""
from fractions import Fraction as F
from ring_count_decoder import observer, recover, supports
from ring_count_components import components
from ring_support_test import example
from ring_unique_count import fractional
from ring_count_measure import dot
from ring_five_needed import tables


if __name__=="__main__":
    for T,c,v in [
        (tables(1),[1,F(1,192),F(1,192)],[1,192,192]),
        (tables(8),[1,F(1,96),F(1,384)],[1,96,384]),
        (fractional(F(1,4)),[1,F(1,2)],[1,2])]:
        B,fifth,used = observer(T)
        qv = dot(B[0][0],v)
        mu = F(sum(c),len(c))
        for i in range(len(T)):
            target = c[i] if i<len(c) else 0
            assert dot(B[0][i],v)==qv*target
            assert sum(fifth(0,i,j,range(len(c)))*w for j,w in enumerate(v))==mu*qv*target
        print("exact normalized eigenvalue",mu)
    T = example(F(3,7))
    B,fifth,used = observer(T)
    assert {k:tuple(v) for k,v in supports(B).items()}==dict(components(T))
    got = list(recover(B,fifth))
    assert any(abs(v[-1]-3/7)<1e-10 for _,_,v in got)
    print("rank and support sizes",[(r,len(S)) for S,r,v in got])
