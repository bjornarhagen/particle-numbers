"""Verify identities by exact tensor interpolation, including the symmetric corner."""
from itertools import product
from fractions import Fraction as F
from ring_merger_tree import signal


def fifth(word,f,g,q,p):
    from math import comb
    a,i = word.count("A"), word.count("I")
    return sum(comb(a,j)*comb(i,3-j)*signal("I"*(3-j)+"A"*j,f,g,q,p)
               for j in range(4))


def check():
    for f,g,q,p in product((F(0),F(1,2),F(1)),repeat=4):
        def D(z):
            return signal("IIIA",f,g,z,p)-signal("IAAA",f,g,z,p)
        assert D(q)-D(0) == 3*p*(3+p)*(1+f-g)*q
        x,y = 3*p*(1-f)/2,3*p*g/2
        assert [signal(w,f,g,q,p) for w in ("III","AAA","IIA","IAA")] == [
                x,y,p+x/3,p+y/3]
        r,s,t = [fifth(w,f,g,q,p) for w in ("IIIA","IAAA","IIIAA")]
        assert (r,s,t)==(2*x+3*p,2*y+3*p,3*x+y+9*p)
        assert (2*t-3*r-s)/6==p
    for p,q in product((F(0),F(1,3),F(2,3),F(1)),repeat=2):
        assert signal("IIIA",0,1,q,p) == 57*p+15*p*p/4-3*p*p*q*(1-q)
        assert signal("IIIAA",0,1,q,p)-signal("IIIAA",0,1,1-q,p) == (
            3*p*p*(3+p)*(2*q-1)**3/2)


if __name__ == "__main__":
    check()
    print("81 regular interpolation nodes and 16 corner nodes passed")
