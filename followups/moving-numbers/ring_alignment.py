"""Alignment is sufficient for equally spaced starts."""
from fractions import Fraction as F
from itertools import product
from ring_large_certificate import LATE, certify
from ring_late_limit import blend


def aligned(s):
    a,b,c = s
    return F(1+a*b+b*c+c*a,4)


if __name__ == "__main__":
    signs = list(product((-1,1),repeat=3))
    assert all(aligned(s) == int(len(set(s))==1) for s in signs)
    # Pairwise independent, with deterministic product.
    for v in (-1,1):
        cases = [(a,b,v*a*b) for a,b in product((-1,1),repeat=2)]
        for j in range(3):
            assert len({(s[j-1],s[j]) for s in cases}) == 4
        assert sum(map(aligned,cases)) == 1
    i,a,mix = certify(*LATE)
    i0 = blend(F(1,4),i,mix)
    a0 = blend(F(1,4),a,mix)
    assert a[1] < i0[0] <= i0[1] < a0[0]
    for key,interval in (("A all equal",a),("I independent",i0),("A independent",a0)):
        print(key,*map(float,interval))
