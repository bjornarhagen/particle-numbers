"""The first ordered nonassociative table in lexicographic binary output order."""
from itertools import product
from blind_tables import table, basis, associative
from mixing_reader import act

I,A,B=basis(3)
LAW=table(((1,0,1),(1,0,1),(1,1,0),(1,1,0)))


def hit(x,y):
    return act(LAW,x,y)


def read(x):
    return (x[0],x[1]+x[2])


def golden(v,w):
    a,b=v
    c,d=w
    return a*c+b*d,a*d+b*c+b*d


def coarse(x):
    i,a,b=x
    return i,a+b,a-b


def update(x,y):
    p,t,h=x
    q,u,k=y
    return p*q+t*u,p*u+t*q+t*u,p*k+(q-u)*h


if __name__=="__main__":
    assert not associative(LAW)
    samples=list(product(range(4),repeat=3))
    for x,y in product(samples,repeat=2):
        z=hit(x,y)
        assert read(z)==golden(read(x),read(y))
        assert coarse(z)==update(coarse(x),coarse(y))
    print("exact products",len(samples)**2)
    for x in (hit(A,B),hit(B,A),hit(hit(A,A),A),hit(A,hit(A,A)),hit(hit(B,A),B)):
        print("I, A, B",x,"view",read(x),"difference",x[1]-x[2])
