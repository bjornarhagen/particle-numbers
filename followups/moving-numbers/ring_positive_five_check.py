"""Compare directly enumerated shortest histories at two retention settings."""
from fractions import Fraction as F
from ring_positive_five import perturb
from ring_four_signatures import shortest


if __name__=="__main__":
    for e in (F(0),F(1,10),F(1,100)):
        for p in (F(1,3),F(1)):
            a,b = [4*shortest(perturb(s,e),p)([3,4],[1],[0]) for s in (0,1)]
            assert b-a==p*e*(28-21*e)/(1600*(1-e)**2)
    print("six direct history contrasts checked")
