"""A sharp worst-case tag budget for arbitrary arrival order."""
from math import comb
from itertools import product


def price(num,d):
    B=0
    while comb(B+d,d)<num:
        B+=1
    return B


def tags(num,d):
    B=price(num,d)
    return sorted((s for s in product(range(B+1),repeat=d) if sum(s)<=B),
                  key=lambda s:(sum(s),s),reverse=True)[:num]


if __name__=="__main__":
    for K in (4,12,64,256):
        print("lengths and tag budgets in 1,2,3,4,8 species",K,
              [price(K,d) for d in (1,2,3,4,8)])
    for d in (1,2,3):
        ts=tags(6,d)
        for i in range(6):
            for j in range(i+1,6):
                assert any(a>b for a,b in zip(ts[i],ts[j]))
        print("six lengths, species and tags",d,ts)
