"""Transfer the one-weight observer to the six-weight writer."""
from itertools import product
from weight_cost import SIX, WEIGHTS
from whole_word import packet

I,A,B,C=SIX[0]


def mass(x):
    return sum(a*b for a,b in zip(WEIGHTS[0],x))


def pool(x,y):
    return tuple(a+b for a,b in zip(x,y))


def collide(x,j,k):
    y=tuple(a-(h==j)-(h==k) for h,a in enumerate(x))
    if min(y)>=0:
        return pool(y,SIX[j][k])


def series(x,j,k):
    start=mass(x)
    while x is not None:
        yield (mass(x)-start)//(-1 if j==0 else 24)
        x=collide(x,j,k)


def tests(x):
    return (series(pool(x,I),0,0),series(pool(x,B),2,1),
            series(pool(x,A),1,2),series(pool(packet(SIX,C,x),A),1,2))


if __name__=="__main__":
    for x in product(range(5),repeat=4):
        i,a,b,c=x
        q=2*a+3*b+10*c
        counts=[max(g) for g in tests(x)]
        assert counts==[i,a,b,q]
        assert 2*i+6*a+3*b+3*q==2*mass(x)
    print("all four final values verified",5**4)
