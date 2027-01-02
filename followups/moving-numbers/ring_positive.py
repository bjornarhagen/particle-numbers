"""A positive family on two groups of X names. Rational coordinates throughout."""
from fractions import Fraction as F
from itertools import product


def table(m,b,w):
    # E, m positive X, m negative X, Y+, Y-, Z
    e,h,q = 2*m*2*b*b,2*m*b,2*b
    r,t = e/(1-e-h),h/(1-e-h)
    z = 2*m+3
    def decode(i):
        if i==0:
            return F(1),F(1),F(0),0,0
        if i<=2*m:
            return b,0,1,1 if i<=m else -1,0
        if i<z:
            return -q,-r,-t,0,1 if i==z-2 else -1
        return 0,-r,-t,0,0

    def row(i,j):
        l,u,d,s,v = decode(i)
        k,a,f,g,y = decode(j)
        d0 = u*f+a*d
        if s==g and s:
            d0 += (int(i==j)-F(1,m))*h/(1-h)
        # Convert the product back from (mass,lambda,mu,d,U,V,H) coordinates.
        tot = (1-u*a-d0)/(1+r+t)
        E = u*a+r*tot
        X = d0+t*tot
        Y = (E+b*X-l*k)/q
        U,V = l*g+k*s+w*v*y,l*y+k*v
        def xmember(c):
            sign = decode(c)[3]
            return ((X+sign*U)/(2*m)
                    +a*((c==i)-F(s==sign,m))
                    +u*((c==j)-F(g==sign,m)))
        return (E,*(xmember(c) for c in range(1,2*m+1)),(Y+V)/2,(Y-V)/2,tot-Y)
    return [[row(i,j) for j in range(z+1)] for i in range(z+1)]


def D(T,i,j):
    return T[i][j][i]/(1+(i==j))


def check(T,m):
    n = range(len(T))
    assert min(x for i in n[1:] for j in n[1:] for x in T[i][j])>0
    for i,j in product(n,repeat=2):
        assert sum(T[i][j])==1 and T[i][j]==T[j][i]
        assert T[i][0][j]==(i==j)
        if 1<=i<=2*m:
            assert D(T,i,j)==D(T,1,j) and D(T,j,i)==D(T,j,1)
    for i,j,k,z in product(n,repeat=4):
        assert sum(T[i][j][u]*T[u][k][z] for u in n)==sum(
            T[j][k][u]*T[i][u][z] for u in n)


if __name__=="__main__":
    a,c = [table(3,F(1,24),w) for w in (0,F(1,12))]
    for T in (a,c):
        check(T,3)
        smallest = min(x for row in T[1:] for v in row[1:] for x in v)
        print("minimum",smallest,"Y+ Y- at X+1",T[7][8][1])
        assert smallest==F(13,2520)
    assert a!=c
    assert all(D(a,i,j)==D(c,i,j) for i,j in product(range(10),repeat=2))
    print("two tables, 20,000 associativity coordinates")
