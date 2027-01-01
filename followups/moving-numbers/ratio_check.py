"""Exact audit. Live coordinates are rational. Discarded ones need only their squares."""
from fractions import Fraction as F
from itertools import product


def check(start,word,C):
    u,d=F(start),F(1)
    value=start
    total=u*u+d*d
    lost=F(0)
    k=F(1,4*C)
    c,s=F(3,5),F(4,5)
    for j,(op,b) in enumerate(word,1):
        def shrink(x,r):
            nonlocal lost
            assert abs(r)<=1
            lost+=(1-r*r)*x*x
            return r*x
        if op=="*":
            u=shrink(u,k*b)
            d=shrink(d,k)
            value*=b
        else:
            d,aux=c*d,s*d
            u,d=shrink(u,k/c),shrink(d,k/c)
            aux=shrink(aux,k*b/(s*s))
            u,rest=c*u+s*aux,c*aux-s*u
            lost+=rest*rest
            value+=b
        assert u*u+d*d+lost==total and u==value*k**j and d==k**j


words=list(product("+*",(-2,-1,0,1,2)))
for word in product(words,repeat=3):
    for start in (-2,1):
        check(start,word,2)
print("three-command rational checks with exact residual norm",2000)
