"""Memory required by a sequence with a zero factor, over the rationals."""
from fractions import Fraction as F
from itertools import product


def dim(rows):
    pivots={}
    for state in rows:
        v=list(map(F,state))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                pivots[j]=[x/v[j] for x in v]
                break
            v=[x-v[j]*y for x,y in zip(v,pivots[j])]
    return len(pivots)


def run(bits):
    x=[1]+[0]*len(bits)
    for j,b in enumerate(bits,1):
        if not b:
            x[0],x[j]=-x[j],x[0]
    return tuple(x)


for n in range(1,11):
    states={run(bits) for bits in product((0,1),repeat=n)}
    assert all(sum(z*z for z in row)==1 for row in states)
    assert dim(states)==n+1
    assert dim([x for x in states if x[0]==0])==n
    print("length, span, zero span",n,n+1,n)

# Re-enter the same two-dimensional plane repeatedly. A finite state
# can report first zero by an unrestricted final nonlinear comparison.
# This illustrates a missing hypothesis of the rank argument.
for n in (3,6,9):
    c,s=F(3,5),F(4,5)
    for bits in product((0,1),repeat=n):
        x,y=1,0
        for b in bits:
            if not b:
                x,y=c*x-s*y,s*x+c*y
        assert (x==1)==all(bits)
print("nonlinear endpoint test in two axes through length nine")
