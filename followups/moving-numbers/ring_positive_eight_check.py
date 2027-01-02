"""Rebuild from the named inputs and check all products in factor coordinates."""
from fractions import Fraction as F
from ring_positive_eight import table8, basis


def compare(A,B):
    n = range(len(A))
    def D(T,i,j):
        return T[i][j][i]/(1+(i==j))
    assert all(D(A,i,j)==D(B,i,j) for i in n for j in n)
    assert all(D(A,i,j)==D(A,1,j) and D(A,j,i)==D(A,j,1)
               for i in range(1,5) for j in n)
    H = (0,1,1,-1,-1)+tuple(0 for _ in n[5:])
    for i in n:
        action = [sum(H[j]*A[i][j][k] for j in n) for k in n]
        assert action==[h*action[1] for h in H]
        for j in n:
            delta = [x-y for x,y in zip(A[i][j],B[i][j])]
            assert delta==[h*delta[1] for h in H]
    return A[5][6][1]-B[5][6][1]


def inputs():
    yield (1,1,1,1,0,0,0,0)
    for z in (-1,1):
        yield (1,F(1,1000),F(-7,1000),0,F(1,2),z,0,0)
    for z in (-1,1):
        yield (1,F(1,1000),F(-7,1000),0,F(-1,2),0,z,0)
    for z in (-1,1):
        yield (1,F(-45888667,996724010000),F(1,2000),F(-10323,996724010),
               F(-32465667,1993448020),0,0,z)
    yield (1,F(21376667,996724010000),F(-1,2000),F(-9657,996724010),
           F(33933667,1993448020),0,0,0)


def times(s,t,w):
    m,l,p,q,u,a,h,v = map(F,s)
    M,L,P,Q,U,A,H,V = t
    return (m*M,l*L,p*P+a*A/15625,q*Q-h*H/498500,l*U+L*u+w*v*V,
            p*A+P*a,q*H+Q*h,l*V+L*v)


if __name__ == "__main__":
    B = list(inputs())
    assert B==basis()
    for w in [0,F(1,1000)]:
        T = table8(w)
        for i,s in enumerate(B):
            for j,t in enumerate(B):
                assert times(s,t,w)==tuple(sum(x*y for x,y in zip(T[i][j],col))
                                           for col in zip(*B))
    A,C = table8(0),table8(F(1,1000))
    assert compare(A,C)==F(1,2000)
    print("independent basis and products checked, all donors and hidden line, gap",compare(A,C))
    for sign in [0,-1]:
        T = table8(0,sign=sign)
        assert min(v for row in T[1:] for c in row[1:] for v in c)>0
        row = lambda i: tuple(t[i]/(1+(i==j)) for j,t in enumerate(T[i]))
        assert row(1)!=row(3)
        TT = table8(F(1,1000),sign=sign)
        assert min(v for row in TT[1:] for c in row[1:] for v in c)>0
        assert all(T[i][j][i]==TT[i][j][i] for i in range(8) for j in range(8))
        gap = 4*sum(z*(x-y) for z,x,y in zip(row(3),T[5][6],TT[5][6]))
        assert gap==F(sign-1,2000000)
        print("control sign, four-particle gap",sign,gap)
