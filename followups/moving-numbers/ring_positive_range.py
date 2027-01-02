"""Exact polynomial certificate for the eight-name family."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from ring_positive_eight import table8, basis


def denominator(N):
    K = 30*N**3-98*N**2-280*N+300
    return (16*N*K)**2*N**4*(N-3)*(N-1)


def named(N):
    K = 30*N**3-98*N**2-280*N+300
    A = N**2+10*N-10
    yield (1,1,1,1,0,0,0,0)
    for side in (1,-1):
        for z in (-1,1):
            yield (1,F(1,N),F(-7,N),0,F(side,2),z*(side==1),z*(side==-1),0)
    for s,v in [(1,-1),(1,1),(-1,0)]:
        p = F(s,2*N)
        l = -F(A*(48+s*(N-1))-160*(N-1)*(3-2*N),N*K)
        q = -F(10*(N-1)*(30+s),K)
        u = -N*(7*l+p-8*q)/16
        yield (1,l,p,q,u,0,0,v)


def polynomial(values):
    # Newton interpolation in u = N-491, converted to ascending monomials
    differences = []
    while values:
        differences.append(values[0])
        values = [b-a for a,b in zip(values,values[1:])]
    co = []
    for k in reversed(range(len(differences))):
        co = [F(a-k*b,k+1) for a,b in zip([0]+co,co+[0])]
        co[0] += differences[k]
    return co


def at(N):
    I = range(8)
    assert list(named(N))==basis(N)
    A,B = table8(0,N),table8(F(1,N),N)
    for s,T in enumerate([A,B]):
        D = [[T[i][j][i]/(1+(i==j)) for j in I] for i in I]
        assert all(D[i]==D[1] for i in I[1:5])
        assert all(row[j]==row[1] for row in D for j in I[1:5])
        for i,j in combinations_with_replacement(I[1:],2):
            for k in I:
                yield (s,i,j,k),denominator(N)*T[i][j][k]


def exception(N):
    return F(N**3-491*N**2-30*N+10,2*N**3)


if __name__ == "__main__":
    points = range(491,507)
    samples = [dict(at(N)) for N in points]
    bad = []
    assert len(samples[0])==448
    for key in samples[0]:
        values = [row[key] for row in samples]
        co = polynomial(values)
        assert min(co[1:])>=0
        if co[0]<=0:
            bad.append(key)
            assert all(z==denominator(n)*exception(n) for z,n in zip(values,points))
    assert bad==[(s,i,i,7) for s in [0,1] for i in [1,2]]
    print("448 endpoint polynomials, exceptional constants",bad)
    print("X1 squared at Z for 491 and 492",exception(491),exception(492))
