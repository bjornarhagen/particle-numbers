"""Separate test using the minimum tolerance, with both endpoints and misses."""
from fractions import Fraction as F
from optical_splits import allowed
from optical_closure import minimum, toy


if __name__=="__main__":
    for i in range(-5,6):
        w = toy(F(i,100))
        for t in (F(1,2000),F(1,400),F(1,200)):
            a,b = allowed(w,t)
            assert a<F(i,100)<b
            for x in (a,b):
                assert minimum(w,x)==t
            for x in (a-t/100,b+t/100):
                assert minimum(w,x)>t
    w = list(toy())
    w[0] *= F(11,10)
    assert allowed(w) is None
    print("33 intervals, 66 excluded points and an impossible fit checked")
