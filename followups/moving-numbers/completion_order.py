"""Exhaust the detection condition on small count alphabets."""
from itertools import product, combinations


def below(x,y):
    return all(i<=j for i,j in zip(x,y))


def self_timed(words):
    return all(sum(w)>0 for w in words) and all(
        not below(x,y) and not below(y,x) for x,y in combinations(words,2))


def families():
    values=list(product(range(3),repeat=2))
    for k in range(1,len(values)+1):
        yield from combinations(values,k)


if __name__=="__main__":
    passing=[w for w in families() if self_timed(w)]
    print("families, passing",sum(1 for w in families()),len(passing))
    print("largest",max(passing,key=len))
