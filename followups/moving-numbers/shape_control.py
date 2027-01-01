"""One tagged reference converts an unbounded weight to a proportion."""
from fractions import Fraction as Q
from itertools import product
from mixing_reader import act, example


def fractions(x):
    # Shared bath. The tag of the right parent is inherited at each contact.
    law=example((2,2,0))
    data=act(law,(1,1,1),x)
    calibration=act(law,(1,1,1),(1,0,0))
    return Q(sum(data),sum(data)+sum(calibration))


if __name__=="__main__":
    for x in product(range(8),repeat=3):
        s=fractions(x)
        assert s/(1-s)==x[0]+x[1]+2*x[2]
    for h in (0,1,2,10,100):
        gap=fractions((h+1,0,0))-fractions((h,0,0))
        assert gap==Q(1,(h+1)*(h+2))
        print("h, red fraction, next gap",h,fractions((h,0,0)),gap)
