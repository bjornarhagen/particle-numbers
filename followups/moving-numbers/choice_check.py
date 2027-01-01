"""A direct inverse check using the spatial shapes, independent of the growth argument."""
from fractions import Fraction as Q
from math import factorial
from relative_series import shape
from triples import dot, inverse, nodes


def calibration(c,lam):
    # Match the Taylor expansion of exp(c d) at d=0 through degree four.
    # Each column is the field response to a unit divided separation moment.
    matrix=[[lam**((k+1)//2)*shape(s,k) for k in range(5)] for s in nodes]
    target=[c**k for k in range(5)]
    rows=inverse(matrix)
    weights=[dot(v,target) for v in zip(*rows)]
    assert [dot(weights,v) for v in zip(*matrix)]==target
    return weights


if __name__=="__main__":
    lam=Q(1,64)
    for c in (Q(0),Q(1,8),Q(1)):
        w=calibration(c,lam)
        norm=sum(map(abs,w))
        assert norm>=factorial(4)*c**4/lam**2
        next_read=dot(w,[lam**3*shape(s,6) for s in nodes])
        assert next_read!=c**6
        print("weight, five-term norm and sixth-moment mismatch",c,float(norm),float(next_read-c**6))
