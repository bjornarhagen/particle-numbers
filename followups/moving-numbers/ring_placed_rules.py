"""Positioned triples expose directed donations in the fourth derivative."""
from fractions import Fraction as F
from itertools import product
from ring_merger_tree import direct

WORDS = ("IAI","AIA","AII","IAA")


def rates(law):
    f,g,q,p = map(F,law)
    return p*(1-f)/2,p*g/2,p*(1-q),p*q


def unpack(v):
    a,b,c,d = v
    p = c+d
    return (1-2*a/p,2*b/p,d/p,p) if p else None


def predicted(w,law):
    a,b,c,d = rates(law)
    donor = {"II":a,"AA":b,"IA":c,"AI":d}
    return donor[w[0]+w[1]] + donor[w[2]+w[1]]


def solve(h):
    c,d = h[0]/2,h[1]/2
    return unpack((h[2]-d,h[3]-c,c,d))


if __name__ == "__main__":
    for n in (4,5,7):
        for law in ((F(1,5),F(4,7),F(1,3),F(2,3)), (0,1,0,1), (0,0,1,0)):
            h = {}
            for t in product("IA",repeat=3):
                w = "".join(t)
                row = [direct(n,w,law,k,(0,1,2),3,2) for k in range(5)]
                assert not any(row[:4])
                h[w] = 4*row[4]/36-10
                assert h[w] == predicted(w,law)
            assert solve([h[w] for w in WORDS]) == (law if law[-1] else None)
        print("checked every placement of labels on sites 0,1,2 of",n)
