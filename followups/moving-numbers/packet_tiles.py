"""Positive counts on a finite board. Apply one step per unit of driver height."""
from itertools import product
from collections import Counter


def blank(m):
    return [(1,0),(m-1,0)]+[(0,0)]*(m-1)


def word(m,a,s):
    return [(1,s),(m-1,(a-s)%m)]+[(0,0)]*(m-1)


def read(m,d):
    return sum(v for _,v in d)%m


def unit(m,r,move):
    if move=="right":
        return [((u+1)%m,v) for u,v in r]
    if move=="up":
        return [(u,(v+1)%m) for u,v in r]
    if move=="shear":
        return [(u,(v+u)%m) for u,v in r]
    raise ValueError(move)


def receive(m,r,d,move):
    before=sorted(Counter(r).values())
    for _,v in d:
        for _ in range(v):
            r=unit(m,r,move)
    assert before==sorted(Counter(r).values())
    return r


def gate(m,a,b,times):
    r=receive(m,blank(m),a,"right" if times else "up")
    return receive(m,r,b,"shear" if times else "up")


if __name__=="__main__":
    pairs=0
    for m in (3,4,5,8,9):
        for i,j,s,t in product(range(m),range(m),(0,1),(0,2)):
            a,b=word(m,i,s),word(m,j,t)
            summed=gate(m,a,b,False)
            multiplied=gate(m,a,b,True)
            assert read(m,summed)==(i+j)%m
            assert read(m,multiplied)==(i*j)%m
            assert read(m,gate(m,summed,multiplied,True))==(i+j)*i*j%m
            pairs+=1
    print("board pairs and chained outputs",pairs)
