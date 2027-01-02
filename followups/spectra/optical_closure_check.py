"""Check endpoints directly in reciprocal space with independently moved wavelengths."""
from fractions import Fraction as F
from optical_closure import minimum, toy


def possible(w,s,e):
    l = [1/(a*(1+e)) for a in w]
    r = [1/(a*(1-e)) for a in w]
    low = max(l[0],(l[1]-r[3])/(1-s),(l[2]-r[4])/(1+s))
    high = min(r[0],(r[1]-l[3])/(1-s),(r[2]-l[4])/(1+s))
    return low<=high


if __name__=="__main__":
    for w in (toy(),toy(F(1,80)),toy(-F(1,100))):
        for s in (0,F(1,80),-F(1,70)):
            t = minimum(w,s)
            assert possible(w,s,t)
            if t:
                assert not possible(w,s,t*F(9999,10000))
    print("direct wavelength boxes checked")
