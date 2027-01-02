"""Use held-out points and direct formulas to check the interpolation."""
from fractions import Fraction as F
from ring_positive_range import at, polynomial, exception, denominator


if __name__ == "__main__":
    samples = [dict(at(N)) for N in range(491,507)]
    coefficients = {k:polynomial([v[k] for v in samples]) for k in samples[0]}
    for n in (490,F(983,2),512,1000,10000):
        for k,value in at(n):
            acc = 0
            for c in reversed(coefficients[k]):
                acc = (n-491)*acc+c
            assert acc==value
            if k==(0,1,1,7):
                assert value==denominator(n)*exception(n)
    lo,hi = F(49106,100),F(49107,100)
    assert exception(lo)<0<exception(hi)
    print("five held-out points including 491.5, transition in",lo,hi)
