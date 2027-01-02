"""Compare with the integer path bounds and test boundary cancellation."""
from decimal import Decimal as D
from quadrant_check import escape
from random_orientation import bounds


if __name__=="__main__":
    for i in range(1,10):
        assert abs(escape(0,i,8))<D("1e-45")
    for a,b in ((1,1),(1,2),(2,2),(3,3),(4,4),(8,8)):
        lo,hi=bounds(a,b,400)
        e=escape(a,b,8)
        assert D(lo.numerator)/D(lo.denominator)-D("1e-25")<=e
        assert e<=D(hi.numerator)/D(hi.denominator)+D("1e-25")
    print("six survival comparisons and nine boundary checks")
