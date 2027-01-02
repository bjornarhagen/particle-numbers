"""Two stochastic tables that agree through four particles and count differently."""
from fractions import Fraction as F
from itertools import product
from ring_count_measure import dot, row, mul
from ring_unique_count import respects


def plus(*vectors):
    return tuple(map(sum,zip(*vectors)))


def scale(a,x):
    return tuple(a*u for u in x)


def tables(t,s=F(1,192),compensate=True):
    # E,X,Y,O,A+,A-,B+,B-,C+,C-
    I = range(10)
    e = [tuple(F(i==j) for j in I) for i in I]
    E,X,Y,O = e[:4]
    P = [O]
    R = []
    for j,alpha in zip((4,6,8),(F(3,4),F(1,2),F(1,2))):
        P.append(plus(scale(alpha,e[j]),scale(1-alpha,e[j+1])))
        R.append(plus(e[j],scale(-1,e[j+1])))
    h = scale(F(1,3),plus(*P[1:]))
    h2 = plus(scale(F(1,3),O),scale(F(2,3),h))
    u = 13*s*(t-1)/12 if compensate else F(0)
    b = (s,s*t,s)
    def group(i):
        return (i-2)//2
    def pair(i,j):
        if i>j:
            return pair(j,i)
        if i==0:
            return e[j]
        if i>=3:
            return P[(group(i)+group(j))%4]
        if j>=3:
            k = group(j)
            base = scale(F(1,3),plus(*(P[(a+k)%4] for a in (1,2,3))))
            if k==0:
                return base
            diff = e[j][j]-P[k][j]
            coeff = diff if j%2==0 else -diff
            if i==1:
                return plus(base,scale(coeff*b[k-1],R[k%3]))
            return plus(base,scale(coeff*s*s/b[(k-2)%3],R[(k-2)%3]))
        if i!=j:
            return plus(h2,scale(s*s,plus(E,scale(-1,O))))
        if i==1:
            return plus(h2,scale(s*t,plus(Y,scale(-1,h))),scale(u,plus(R[0],R[1])))
        return plus(h2,scale(s/t,plus(X,scale(-1,h))),scale(-u/t,plus(R[0],R[2])))
    return [[pair(i,j) for j in I] for i in I]


def signatures(T):
    I = range(len(T))
    D = [row(T,i) for i in I]
    probes = D+list(zip(*D))
    return D,[[dot(q,T[i][j]) for q in probes] for i,j in product(I,repeat=2)]


if __name__=="__main__":
    s = F(1,192)
    A,B = (tables(t,s) for t in (1,8))
    assert signatures(A)==signatures(B)
    for T,z in ((A,1),(B,2)):
        c = (1,s*z,s/z)+(0,)*7
        assert respects(T,c)
        assert not respects(B if z==1 else A,c)
        I = range(10)
        assert all(T[0][i][j]==(i==j) for i,j in product(I,repeat=2))
        assert all(T[i][j]==T[j][i] and sum(T[i][j])==1 and min(T[i][j])>=0
                   for i,j in product(I,repeat=2))
        for i,j,k in product(I,repeat=3):
            assert all(sum(T[i][j][v]*T[v][k][out] for v in I)==
                       sum(T[j][k][v]*T[v][i][out] for v in I) for out in I)
        cube = mul(T,T[1][1],T[0][1])
        assert cube[0]==(s*z)**3
        print("c(X), c(Y), unit in X cubed",c[1],c[2],cube[0])
