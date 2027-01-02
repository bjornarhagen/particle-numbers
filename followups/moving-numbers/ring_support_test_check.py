"""The hidden fractional parameter appears in four-particle histories."""
from fractions import Fraction as F
from ring_support_test import example, recover
from ring_four_signatures import shortest
from ring_late_moments import graded
from ring_count_components import components
from ring_positive_eight import table8


if __name__=="__main__":
    for j in range(11):
        t = F(j,10)
        read = shortest(example(t),F(1))
        assert 4*read([1],[2,4],[1])==76+2*t
        read.clear()
    for T in [graded(3,0),graded(3,1),table8(0),table8(F(1,1000))]:
        assert recover(T)==dict(components(T))
    print("eleven history calibrations and four additional support comparisons")
