"""The trace identity includes a half-tie correction, even off the kernel."""
from fractions import Fraction as F
from itertools import product
from ring_positive import table
from ring_hidden_family import family


def D(T,i,j):
    return F(T[i][j][i])/(1+(i==j))


if __name__ == "__main__":
    cases = 0
    for T in (family(1),table(3,F(1,24),0)):
        n = range(len(T))
        assert any(sum(T[i][j][i] for i in n)!=sum(D(T,i,j) for i in n) for j in n)
        for j in n:
            assert sum(T[i][j][i] for i in n)==sum(D(T,i,j) for i in n)+D(T,j,j)
        for i,j in product(n[1:],repeat=2):
            if i==j or any(D(T,k,i)!=D(T,k,j) for k in n):
                continue
            v = T[i][i][i]-2*T[i][j][i]+T[j][j][i]
            assert v==T[j][j][i]
            if len(n)==5:
                assert v==0
            else:
                assert v>0
            cases += 1
    assert cases==32
    print("opposite-sign pair tests including sparse exception",cases)
