"""Recover parameters from the literal spatial generator at non-grid points."""
from fractions import Fraction as F
from ring_merger_tree import direct, signal


def solve(law):
    def reading(word,losses):
        left = len(word)-losses
        a,b = [direct(3,word,law[:3]+(v,),losses+3,left=left) for v in (law[3],0)]
        return (a-b)*3**losses
    r,s,t = [reading(w,2) for w in ("IIIA","IAAA","IIIAA")]
    p = (2*t-3*r-s)/6
    f,g = 1-(r-3*p)/(3*p),(s-3*p)/(3*p)
    a = reading("IIIA",3)
    if 1+f-g:
        b = reading("IAAA",3)
        base = signal("IIIA",f,g,0,p)-signal("IAAA",f,g,0,p)
        q = (a-b-base)/(3*p*(3+p)*(1+f-g))
    else:
        from math import isqrt
        d = 1-4*(57*p+15*p*p/4-a)/(3*p*p)
        u = F(isqrt(d.numerator),isqrt(d.denominator))
        assert u*u==d
        c = reading("IIIAA",4)
        candidates = {v for v in ((1-u)/2,(1+u)/2) if signal("IIIAA",0,1,v,p)==c}
        q, = candidates
    return f,g,q,p


if __name__ == "__main__":
    for law in ((F(1,5),F(2,3),F(4,7),F(7,9)),(0,1,F(3,5),F(2,7))):
        recovered = solve(law)
        assert recovered==law
        print("recovered",*map(str,recovered))
