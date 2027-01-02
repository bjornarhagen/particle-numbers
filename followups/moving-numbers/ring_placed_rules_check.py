"""Enumerate movements with the headings chosen at birth, without lazy sampling."""
from fractions import Fraction as F
from itertools import combinations,product
from ring_placed_rules import WORDS, solve


def shortest(n,w,law):
    f,g,q,p = map(F,law)
    total = 0
    for dirs in product((-1,1),repeat=3):
        for i,j in combinations(range(3),2):
            k = 3-i-j
            # Two moves then two reactions. First pair chosen from three.
            for x,y in product(range(3),repeat=2):
                sites = [(l+dirs[l]*((l==x)+(l==y)))%n for l in range(3)]
                total += int(len(set(sites))==1)
            # One move before each reaction.
            for mover in (i,j):
                site = (mover+dirs[mover])%n
                if site != i+j-mover:
                    continue
                u = (f,q,g)[(w[i]=="A")+(w[j]=="A")]
                for z,r in zip("IA",(1-u,u)):
                    parents = [dirs[h] for h in (i,j) if w[h]==z]
                    a = p if parents else F(0)
                    total += r*int((k+dirs[k])%n==site)
                    for d in (-1,1):
                        chance = (1-a)/2+a*parents.count(d)/max(1,len(parents))
                        total += r*chance*int((site+d)%n==k)
    return F(total,8)


if __name__ == "__main__":
    for n in (4,6,11):
        for l in ((0,0,1,1),(1,0,F(1,2),F(1,5)),(F(3,8),F(9,10),F(1,7),F(5,6))):
            assert solve([4*shortest(n,w,l)-10 for w in WORDS]) == l
    print("verified directed donors by enumerating shortest histories")
