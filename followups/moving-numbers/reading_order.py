"""Species exchange as a separately priced reversible analyzer."""
from itertools import product
from fractions import Fraction as Q


def views(x,r):
    s=sum(x)
    return tuple(r*s-(r-1)*v for v in x)


def invert(y,r):
    s=Q(sum(y),1+2*r)
    return tuple((r*s-v)/(r-1) for v in y)


if __name__=="__main__":
    for r in (2,3,5):
        cases=list(product(range(10),repeat=3))
        assert all(invert(views(x,r),r)==x for x in cases)
        for n in (1,2,3):
            print("r, views, responses",r,n,len({views(x,r)[:n] for x in cases}))
        assert views((r,r,0),r)[:2]==views((0,0,r+1),r)[:2]
