"""Literal labelled calculation for the instantaneous contact limit."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from ring_sign_change import paths,starts

n=8


@lru_cache(None)
def row(s,k,label):
    if len(s)==1:
        return F(1)
    for i,(p,d) in enumerate(s):
        for j,(q,e) in enumerate(s[:i]):
            if p==q:
                rest=s[:j]+s[j+1:i]+s[i+1:]
                choices=(d,e) if label==0 else (-1,1)
                return sum(row(rest+((p,v),),k,label) for v in choices)/2
    if not k:
        return F(0)
    b=(3-len(s))*row(s,k-1,label)
    for i,(p,d) in enumerate(s):
        b+=row(s[:i]+(((p+d)%n,d),)+s[i+1:],k-1,label)
    return b/3


for k,(X,m) in enumerate(paths(n,13)):
    for d in (0,1,2,3):
        gap=0
        for signs in product((-1,1),repeat=3):
            s=tuple(zip((0,d,n//2),signs))
            gap+=row(s,k,0)-row(s,k,1)
        assert gap/8==F(sum(X[z][x][y] for z,x,y in starts(n,d)),16*m)
print("labelled exact comparisons",52)
