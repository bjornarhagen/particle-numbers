"""Directed deficits between four-reader codes at a known initial weight."""
from itertools import product
from one_view import weight, drops


def deficit(y,x):
    return sum(max(0,b-a) for b,a in zip(y,x))


def distance(x,y):
    assert weight(x)==weight(y)
    return deficit(drops(x),drops(y))


def neighbours(W):
    for i in range(W+1):
        for a in range(W-i+1):
            s=W-i-a
            if not s%2:
                for b in range(s//2+1):
                    yield i,a,b,s//2-b


if __name__=="__main__":
    pairs=0
    for W in range(1,20):
        pool=list(neighbours(W))
        nearest=3
        for j,x in enumerate(pool):
            for y in pool[:j]:
                d=distance(x,y)
                nearest=min(nearest,d)
                assert d>=2
                if d==2:
                    assert x[:2]==y[:2] and abs(x[2]-y[2])==1
                pairs+=1
        assert nearest==(3 if W==1 else 2)
    print("same-weight comparisons",pairs)
