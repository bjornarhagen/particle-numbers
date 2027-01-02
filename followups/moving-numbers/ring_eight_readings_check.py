"""Enumerate the eight placements against the predicted linear readings."""
from fractions import Fraction as F
from ring_positive import table, D
from ring_four_signatures import shortest


if __name__=="__main__":
    p = F(2,3)
    for w in (0,F(1,12)):
        t = table(3,F(1,24),w)
        read = shortest(t,p)
        for i in range(10):
            for z in (0,1,7,8):
                assert 4*read([i],[z],[0])==10+p*(D(t,i,z)+D(t,0,z))
            for z in (1,2,4,5):
                assert 4*read([0],[i,z],[0])==76+2*p*t[i][z][0]
            read.clear()
        print("80 direct history checks at w =",w)
