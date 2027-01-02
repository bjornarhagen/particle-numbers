"""Finite contact coupling and exact binomial tails from rounded endpoints."""
from fractions import Fraction as F
from ring_small_light import absolute


def below(a,n,j):
    b=10000-a
    term=b**n
    out=0
    for k in range(j):
        out+=term
        v=term*(n-k)*a
        assert v%((k+1)*b)==0
        term=v//((k+1)*b)
    return F(out,10000**n)


K=10**6
# Two contact waits of at most 50/K each. Use exp(50) >= 50^10 / 10!.
from math import factorial
err=F(5,K)+2*F(factorial(10),50**10)+F(300,K)
assert err<F(31,100000)
for t,(i,a),r in absolute(32,4,(8,16,32)):
    assert (i-a if t==8 else a-i)>2*err+2*r
    if t==32:
        assert i+r+err<F(4971,10000) and a-err>F(5435,10000)
x=1-below(4971,2600,1353)
y=below(5435,2600,1353)
assert max(x,y)<F(1,100)
print("errors bounded by",float(x),float(y))
