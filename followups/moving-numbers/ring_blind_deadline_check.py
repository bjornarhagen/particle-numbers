"""A sign change with a uniqueness certificate on 0<t<=32."""
from fractions import Fraction as F
from math import factorial
from ring_one_time import graph, launches, path_counts
from ring_blind_deadline import bounds, compare


if __name__=="__main__":
    K = 920
    U,V = ([r[0] for r in path_counts(graph(5,[launches(5)],s),K)] for s in [0,1])
    assert U[:5]==V[:5]
    assert all(x>y for x,y in zip(U[5:32],V[5:32]))
    assert all(x<y for x,y in zip(U[32:],V[32:]))
    d32 = F(V[32]-U[32],16*720**32)
    tail = F(factorial(32)*320**(K+1-32),factorial(K))/(1-F(320,K+1))
    assert tail<d32
    print("last certified tick",K,"scaled derivative term and tail",float(d32),float(tail))
    for t,sign in [(F(33315449989,10**10),-1),(F(33315449990,10**10),1)]:
        lo,hi = compare(*(bounds(a[:201],720,t) for a in (U,V)))
        assert lo*sign>0 and hi*sign>0
        print(t,"gap sign",sign)
