"""Brute-force likelihood sums for small tables under a genuinely fixed clock."""
from fractions import Fraction as F
from itertools import product
from math import comb
from clock_mimic import law
from second_setting import probability, region


if __name__=="__main__":
    checks=0
    for n in range(1,13):
        for q in (F(1,3),F(1),F(7,3)):
            cutoff=list(region(n))
            total=F(0)
            z=law(1,q)
            w=law(1,2*q)
            for a,b in product(range(n+1),repeat=2):
                if b<=cutoff[a+b][1]:
                    total+=comb(n,a)*comb(n,b)*q**a*(2*q)**b/((1+q)*(1+2*q))**n
            assert total==probability(n,z,w) and total<=F(1,20)
            checks+=1
    print("small direct checks",checks)
