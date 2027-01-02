"""Finite comparison of two named associative stochastic particle tables."""
from fractions import Fraction as F
from itertools import product
from ring_four_signatures import donor
from ring_hidden_family import family
from ring_positive import table
from ring_positive_five import perturb
from ring_observable_ideal import span, dot


def compare(T,S,p=F(1)):
    assert len(T)==len(S) and 0<p<=1
    n = range(len(T))
    for i,j in product(n,repeat=2):
        if donor(T,p,i,j)!=donor(S,p,i,j):
            return False,("donor",i,j)
    _,rows,ranks = span(T,p)
    for i,j in product(n,repeat=2):
        for k,r in enumerate(rows):
            if dot(r,T[i][j])!=dot(r,S[i][j]):
                return False,("visible product",i,j,k)
    return True,("common quotient rank",len(rows),"launch bound",2*(len(T)-ranks[0])+5)


if __name__=="__main__":
    cases = [(family(0),family(1),True),
             (table(3,F(1,24),0),table(3,F(1,24),F(1,12)),True),
             (perturb(0,F(1,10)),perturb(1,F(1,10)),False),
             (family(0),perturb(0,F(1,10)),False)]
    for a,b,expected in cases:
        ok,why = compare(a,b)
        assert ok==expected
        print(len(a),ok,*why)
