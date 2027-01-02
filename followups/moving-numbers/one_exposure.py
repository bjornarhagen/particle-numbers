"""Observe at one independent exponential time. Exact first and second moments."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from one_view import weight
from unforced_weight import transitions


@lru_cache(None)
def moments(x,q,s=2,m=1):
    w=weight(x)
    rate=F(q)
    a,b=rate*w,rate*w*w
    for y,r in transitions(x,s,m):
        u,v=moments(y,q,s,m)
        a+=r*u
        b+=r*v
        rate+=r
    return a/rate,b/rate


def packets(bound):
    for i,a,b,c in product(range(bound+1),repeat=4):
        if b>=c and i+a+2*(b+c)<=bound:
            yield (i,a,b+1,c+1)


def groups(bound,q):
    answer={}
    for x in packets(bound):
        a,b=moments(x,q)
        assert b>=a*a
        answer.setdefault(a,[]).append(x)
    return answer


if __name__=="__main__":
    for q in (F(1,2),1,2,3,4,5,10):
        table=groups(10,q)
        print("rate, packets, distinct means",q,sum(map(len,table.values())),len(table))
    for x in ((1,0,1,1),(0,1,1,1),(1,0,3,1),(0,1,3,1)):
        print(x,moments(x,1)[0])
