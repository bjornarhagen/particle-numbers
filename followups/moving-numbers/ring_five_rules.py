"""All ordered two-light truth tables with hidden fair order."""
from fractions import Fraction as F
from itertools import product
from ring_merger_tree import signal


def rules():
    for f,x,y,g in product(range(2),repeat=4):
        if x <= y:
            yield f"{f}{x}{y}{g}", (f,g,F(x+y,2))


if __name__ == "__main__":
    readings = {}
    for bits,law in rules():
        w = 4*signal("IIIAA",*law,1)
        assert w.denominator == 1 and w not in readings
        readings[w] = bits
        print(bits,w)
    assert len(readings)==12
    for m in (2,3,4):
        for k in range(m+1):
            w = "I"*k+"A"*(m-k)
            assert signal(w,0,1,0,1) == signal(w,0,1,1,1)
    assert signal("IIAA",0,0,0,1) - signal("IIAA",0,0,1,1) == 8
