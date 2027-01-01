"""Check grouping failures and limited access to the first motion."""
from math import sin,sinh,exp


if __name__=="__main__":
    for name,f in (("rotation",sin),("hyperbolic",sinh)):
        # Scalar controls only. No first planar action is asserted here.
        r=lambda t:f(t)/f(1)
        assert r(1)==1
        for b in (-.75,.2,.5,1.4):
            assert abs(r(r(b))-r(b))>1e-4
        print(name,"normalized scalar defect",round(r(r(.5))-r(.5),7))
    # Conjugate translation by a smooth change of spatial coordinate.
    def shift(a):
        return a+(exp(-1/(a-1)) if a>1 else 0)
    for i in range(-20,21):
        a=i/20
        assert shift(a)==a
    assert shift(2)>2.36
    print("first action beyond test interval",round(shift(2),8))
