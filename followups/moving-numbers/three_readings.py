"""Coordinate checks for an additive model of a scalar plus an upper triangular matrix."""
from itertools import permutations, product


def det(M):
    s=0
    for p in permutations(range(4)):
        term=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        for i,j in enumerate(p):
            term*=M[i][j]
        s+=term
    return s


def coords(W,x):
    return tuple(sum(i*j for i,j in zip(row,x)) for row in W)


def law(r):
    E=tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
    return (E,)+tuple((E[i],)+tuple(tuple(map(int,s)) for s in row.split()) for i,row in enumerate(r,1))


def matrix(x,y):
    w,u,v,h=x
    a,b,c,d=y
    return w*a,u*b,v*c,u*d+h*c


def check(T,W):
    E=T[0]
    assert det(W)!=0 and coords(W,E[0])==(1,1,1,0)
    for i,j in product(range(4),repeat=2):
        assert T[i][0]==E[i] and min(T[i][j])>=0
        assert coords(W,T[i][j])==matrix(coords(W,E[i]),coords(W,E[j]))
        assert sum(T[i][k][j] for k in range(4))>0
        assert sum(T[k][i][j] for k in range(4))>0
    assert any(T[i][j]!=T[j][i] for i,j in product(range(4),repeat=2))


BINARY=law(("1000 0001 0010","0010 1101 1101","0001 1110 1110"))
SIMPLE=((1,1,2,2),(1,-1,0,0),(1,1,-1,-1),(0,0,1,-1))


if __name__=="__main__":
    check(BINARY,SIMPLE)
    print("determinant",det(SIMPLE))
    for n in range(1,25):
        if n==1:
            full=plain={(1,1,1,0)}
        full={matrix(x,coords(SIMPLE,e)) for x in full for e in BINARY[0]}
        plain={matrix(x,coords(SIMPLE,e)) for x in plain for e in BINARY[0][1:]}
        assert len(full)==2*n+2 and len(plain)==2*n+1
    print("length, distinct, distinct without unit",n,len(full),len(plain))
