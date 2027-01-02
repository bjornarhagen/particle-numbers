"""Threshold recursion in the opposite direction, plus a finite timing control."""
from fractions import Fraction as F
from itertools import product
from ring_independent_clock import errors


def upper(p,n,j):
    a=p.numerator
    b=p.denominator-a
    total=term=a**n
    for k in range(n,j,-1):
        term,rem=divmod(term*k*b,(n-k+1)*a)
        assert rem==0
        total+=term
    return F(total,p.denominator**n)


for x,y,n,j in ((F(".77601"),F(".80738"),3750,2971),(F(".71477"),F(".76460"),1700,1259)):
    assert errors(x,y,n,j)==(upper(x,n,j),1-upper(y,n,j))
    print("reversed tails verified",n,j)
# For each path, a threshold time is before, in, or after its allowed window.
cases=0
for states in product(range(3),repeat=4):
    lower=sum(t==0 for t in states)
    higher=sum(t!=2 for t in states)
    for choices in product((0,1),repeat=4):
        count=sum(t==0 or (t==1 and v) for t,v in zip(states,choices))
        assert lower<=count<=higher
        cases+=1
print("pathwise endpoint comparisons",cases)
