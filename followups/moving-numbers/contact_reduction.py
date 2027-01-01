"""Consume one selected pair at a time. No whole-packet multiplication here."""
from itertools import product
from blind_comparison import I, A, B, C, BINARY, diff, linear, gated, mul

allowed={(i,j) for i,j in product(range(4),repeat=2)
         if diff(BINARY[i][j])==diff(BINARY[0][i])+diff(BINARY[0][j])}


def contact(x,i,j):
    y=tuple(n-(k==i)-(k==j) for k,n in enumerate(x))
    if min(y)>=0:
        return tuple(a+b for a,b in zip(y,BINARY[i][j]))


def end(x):
    i,a,b,c=x
    if not (c or min(a,b)):
        return (int(i>0 and a+b==0),a,b,0)
    d=b-a
    return (0,max(-d,0),max(d,0),1)


def cost(x):
    i,a,b,c=x
    assert c or min(a,b)
    r=min(a,b)
    k=c+r-1
    return k+r,k,i+k


def rank(x):
    i,a,b,c=x
    return i+a+3*(b+c)


if __name__=="__main__":
    assert allowed=={(1,2),(3,3)}|{(i,j) for i,j in product(range(4),repeat=2) if i*j==0}
    for i,j in product(range(4),repeat=2):
        assert rank(BINARY[i][j])+1==rank(BINARY[0][i])+rank(BINARY[0][j])
    edges=0
    for x in product(range(8),repeat=4):
        children=0
        for i,j in sorted(allowed):
            y=contact(x,i,j)
            if y is None:
                continue
            assert rank(y)+1==rank(x) and end(y)==end(x)
            if x[3] or min(x[1:3]):
                assert sum(cost(y))+1==sum(cost(x))
            children+=1
        assert (children==0)==(x==end(x))
        edges+=children
    print("tested steps",edges)
    for n in (1,2,3,8,12):
        x=I
        for _ in range(n):
            x=mul(x,(2,0,1,0))
        for reader in (linear,gated):
            s=reader(x,x)
            assert end(s)==C
            print("n, preparation, size, AB, CC, identity, total",n,reader.__name__,
                  sum(s),*cost(s),sum(cost(s)))
