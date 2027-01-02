"""Enumerate endpoint types and the two admissible choices along each path."""
from fractions import Fraction as F
from itertools import combinations_with_replacement


def match(rows,r):
    result=[0]*4
    for (last,first),mass in rows.items():
        # Read now if at most two remain, otherwise at first loss or the deadline.
        stop=first if first<3 else max(2,last)
        assert last<=stop<=first
        result[stop]+=mass*(1-r)
        result[last]+=mass*r
    return tuple(result[1:])


keys=list(combinations_with_replacement((1,2,3),2))
cases=0
for weights in combinations_with_replacement(range(1,6),len(keys)):
    p=dict(zip(keys,[F(x,sum(weights)) for x in weights]))
    for t in range(6):
        r=F(t,5)
        a,b,c=match(p,r)
        assert a==p[1,1]+r*(p[1,2]+p[1,3])
        assert c==p[3,3] and a+b+c==1
        cases+=1
print("stopping and histogram checks",cases)
