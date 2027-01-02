"""Three independent one-site errors give cubic terminal-weight probabilities."""
from fractions import Fraction as F
from itertools import product
from math import comb
from functools import lru_cache
from ring_place import placed


@lru_cache(None)
def responses(a,q,x=1,y=2):
    # Rows condition on how many particles miss their specified site.
    rows=[[F(0)]*3 for j in range(4)]
    for b,d,h in product((-1,0,1),repeat=3):
        j=abs(b)+abs(d)+abs(h)
        for t,p in enumerate(placed((x+d-b)%5,(y+h-b)%5,a,q,True)):
            rows[j][t]+=p/(comb(3,j)*2**j)
    return tuple(tuple(row) for row in rows)


def column(rows,j):
    return tuple(r[j] for r in rows)


def mix(c,e):
    return tuple((1-e)*a+e*b for a,b in zip(c,c[1:]))


def cut(c,e):
    left=[]
    right=[]
    while c:
        left.append(c[0])
        right.append(c[-1])
        c=mix(c,e)
    return tuple(left),tuple(right[::-1])


def interval(c,lo,hi):
    assert 0<=lo<hi<=1
    return cut(cut(c,hi)[0],F(lo,hi))[1]


def value(c,e):
    return cut(c,e)[0][-1]


def curve(a,q,e,x=1,y=2):
    return tuple(value(p,e) for p in zip(*responses(a,q,x,y)))


def subtract(c,d):
    return tuple(a-b for a,b in zip(c,d))


def monotone(c):
    return all(a>b for a,b in zip(c,c[1:]))


if __name__=="__main__":
    for q in (F(1,2),F(1)):
        i,a=[responses(t,q) for t in (0,1)]
        zero=column(i,0)
        assert zero==column(a,0)
        gap=subtract(column(i,2),column(a,2))
        for r in (F(1,4),F(1,2)):
            z=cut(zero,r)[0]
            d=cut(gap,r)[0]
            assert monotone(z) and min(d)>0
            # A high-error A can exceed a zero-error I on two losses alone.
            assert value(column(a,2),r)>i[0][2]>a[0][2]
            print(q,r,"zero loss endpoints and gap floor",*[round(float(x),9)
                  for x in (z[0],z[-1],min(d))])
        assert zero[-1]>zero[-2]
        print("zero controls",*[round(float(x),8) for x in zero])
        print("gap controls",*[round(float(x),8) for x in gap])
