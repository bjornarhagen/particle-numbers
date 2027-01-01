"""The six-weight writer with one count coordinate varying at each length."""
from itertools import product
from weight_cost import SIX
from whole_word import packet


def totals(n):
    i,t,c=0,1,0
    for _ in range(n-1):
        i,t,c=3*t,i+3*t+5*c,t+4*c
    return i,t,c


def original(n,z):
    i,t,c=totals(n)
    assert 0<=z<2**n
    a=(t-2**n+1)//2+z
    return i,a,t-a,c


if __name__=="__main__":
    I,A,B,C=SIX[0]
    states={I}
    for n in range(1,13):
        states={packet(SIX,x,y) for x,y in product(states,(A,B))}
        assert states=={original(n,z) for z in range(2**n)}
        if n in (1,2,3,4,8,12):
            print("n, I, A+B, C, minimum A, maximum A",n,*totals(n),
                  original(n,0)[1],original(n,2**n-1)[1])
