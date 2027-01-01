"""Exact rotation verification at rationally chosen shear parameters."""
from fractions import Fraction as F
from itertools import product
from math import isqrt


def trial(n):
    # Choose a rational lower approximation to the largest feasible gain.
    gain=(isqrt((4*n*n+1)*10**24)-10**12)*F(1,2*n*10**12)
    assert gain**2+gain/n<=1
    bits=gain**n
    delta=bits/(4*n+1)
    for commands in product((-1,1),repeat=n):
        d=F(1)
        x=F(0)
        for offset in commands:
            old=x*x+d*d
            x,d=gain*(x+d*offset/n),gain*d
            assert x*x+d*d<=old
        answer=sum(commands)
        assert n*x/d==answer
        for i,j in product((-1,1),repeat=2):
            err=abs(n*(x+i*delta)/(d+j*delta)-answer)
            assert err<=F(1,2)
            if err==F(1,2):
                assert j==-1 and answer==i*n


for n in range(1,10):
    trial(n)
print("signed addition paths and corners of the final error box",4*(2**10-2))
