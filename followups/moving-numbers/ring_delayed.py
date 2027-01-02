"""An early light has a 16-unit head start eight sites from the next."""
from fractions import Fraction as F
from ring_unit import unit,expo,binom_errors
from ring_merge import unmerged


def delayed():
    n=65536
    r=F(2,5)
    psi=F(3,2)*(expo(r)-1)+F(1,2)*(expo(-r)-1)
    extra=16*((expo(r)+expo(-r))/2-1)
    assert extra+(n//8)*psi-(n//4-8)*r < -F(n,40)
    # E|displacement| <= sqrt(16). The two-tag bound is affine before clipping.
    x,y=unit(n,2,unmerged(n//8,8+4))
    assert x<F(93,1000) and y>F(444,1000)
    errors=binom_errors(F(93,1000),F(444,1000),36,9)
    assert max(errors)<F(1,100)
    print("positive bounds",float(x),float(y))
    print("errors",*map(float,errors))


if __name__=="__main__":
    delayed()
