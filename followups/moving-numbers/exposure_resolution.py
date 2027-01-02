"""Price the worst separation of the one-clock mean, with or without a starting weight."""
from fractions import Fraction as F
from math import log, ceil
from one_view import weight
from one_exposure import packets, moments


def gap(bound,q,known=False):
    data=sorted((weight(x) if known else 0,moments(x,q)[0],x) for x in packets(bound))
    return min((v-u,x,y) for (a,u,x),(b,v,y) in zip(data,data[1:]) if a==b)


def original(x):
    return x[0],x[1],x[2]-1,x[3]-1


def cost(bound,q,known=False):
    g,x,y=gap(bound,q,known)
    # Rounded upward on log(200), using 5.3 as a rational upper bound.
    n=ceil(F(53,5)*(bound+2)**2/g**2)
    return q,float(g),original(x),original(y),n


if __name__=="__main__":
    grid=[F(1,4),F(1,2),1,2,3,4,5,8,10,16,32,64]
    assert log(200)<5.3
    for bound in (2,4,6,8,10):
        print("weight through",bound)
        for known in (False,True):
            q=max(grid,key=lambda q:gap(bound,q,known)[0])
            print("known start",known,*cost(bound,q,known))
    print("unit clock",*cost(10,1))
