"""Parity copy bounds from a timed event and a fair shared toggle."""
from fractions import Fraction as F
from ring_trigger import bounds


def masked(n,even,odd):
    return (1-(1-even)**n+(1-odd)**n)/2


def indistinguishable(n):
    return F(1,2**(n+1))


if __name__=="__main__":
    x,y=bounds()[-2:]
    for n in range(4,9):
        risk=masked(n,x,y)
        assert risk>=indistinguishable(n)
        print(n,"worst error at least, shared toggle at most",float(indistinguishable(n)),
              "%.10f"%float(risk))
    assert indistinguishable(5)>F(1,100)>masked(6,x,y)
    assert max(1-(1-x)**7,(1-y)**7)<F(1,100)
