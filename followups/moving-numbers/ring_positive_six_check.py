"""Recover the joint D moments for crossing stacks of two and three inputs."""
from fractions import Fraction as F
from math import prod
from itertools import product
from ring_four_signatures import point, shortest, donor
from ring_middle_stack import compositions, coefficient


if __name__=="__main__":
    # The unit and an absorbing second name. W contains that name.
    E,X = point(2,0),point(2,1)
    T = ((E,X),(X,X))
    p = F(2,3)
    r = shortest(T,p)
    for m,k in ((2,4),(3,3)):
        for n in range(1,k+1):
            B = (1,)*n
            lhs = 4*(r((1,)*m,B,(0,))-r((0,)*m,B,(0,)))
            # Every block from B returns X. The E reference never donates to X.
            rhs = sum(coefficient(m,s)*donor(T,p,1,1)**len(s) for s in compositions(n))
            assert lhs==rhs
    print("seven shortest-history contrasts verified including both seven-particle cases")
