"""Direct partial and instantaneous absorption systems at rational Laplace arguments."""
from fractions import Fraction as F
from itertools import product
from ring_walk import solve
from ring_bias import read


def hit(n,d,s):
    rows=[]
    rhs=[]
    for j in range(1,n):
        row={j-1:s+2}
        v=0
        for sign in (-1,1):
            rate=1+sign*d
            if 0<j+sign<n:
                row[j-1+sign]=-rate
            else:
                v+=rate
        rows.append(row)
        rhs.append(v)
    return (1+sum(solve(rows,rhs)))/n


cases=0
for n,k,s in product(range(2,14),(1,4),(1,2,7)):
    prev=None
    for j in range(5):
        d=F(j,4)
        x,f=read(n,1,k,s,d)
        y=hit(n,d,s)
        if prev:
            u,g,v=prev
            assert x-u==f*g*(y-v)
            assert (x>u)==(n>=3)
            cases+=1
        prev=x,f,y
print("finite-absorption transfer checks",cases)
