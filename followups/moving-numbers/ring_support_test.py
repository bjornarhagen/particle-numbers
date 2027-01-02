"""Recover the support family and test a three-particle obstruction."""
from fractions import Fraction as F
from ring_count_components import components, tensor
from ring_unique_count import fractional, respects
from ring_four_signatures import point
from ring_hidden_family import associative
from ring_count_measure import row, dot


def example(t):
    # E=0. A=1 and B=2 form a group of order two. Z=3 absorbs.
    # In a nonunit product replace x=4 by B with chance t and Z otherwise.
    def pair(i,j):
        if min(i,j)==0:
            return point(5,max(i,j))
        a,b = [t if z==4 else int(z!=3) for z in (i,j)]
        target = 1+((i in (2,4))!=(j in (2,4)))
        return tuple(a*b*(u==target)+(1-a*b)*(u==3) for u in range(5))
    return [[pair(i,j) for j in range(5)] for i in range(5)]


def recover(T):
    I = range(len(T))
    seen = {}
    for a in I:
        q = row(T,a)
        S = tuple(i for i in I if any(dot(q,T[i][j]) for j in I))
        if a in S:
            seen.setdefault(S,[]).append(a)
    return {S:tuple(C) for S,C in seen.items()}


if __name__=="__main__":
    D = None
    for t in (F(0),F(1,5),F(1,2),F(1)):
        T = example(t)
        assert associative(T) and respects(T,(1,1,1,0,t))
        assert recover(T)==dict(components(T))
        rows = [row(T,i) for i in range(5)]
        if D is not None:
            assert D==rows
        D = rows
        assert dot(row(T,1),T[2][4])==t/2
        print("t",t,"supports",list(recover(T)))
    A = fractional(F(1,4))
    for T in [A,tensor(A,A),tensor(A,example(F(1,3)))]:
        assert recover(T)==dict(components(T))
