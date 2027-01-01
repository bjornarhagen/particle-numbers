"""A short exact polynomial identity forces the mass row off all nonzero levels."""
from fractions import Fraction as Q
from itertools import product


def selector(levels):
    # Product of (1-z/r²) over distinct nonzero absolute primitive values r.
    p=[Q(1)]
    for t in sorted(set(x*x for x in levels if x)):
        p=[a-b/t for a,b in zip(p+[0],[0]+p)]
    return p


if __name__=="__main__":
    values=[Q(-1),Q(0),Q(1,2),Q(1)]
    for v in product(values,repeat=5):
        p=selector(v)
        for t in v:
            assert sum(a*t**(2*i) for i,a in enumerate(p))==int(t==0)
    print("zero-level selector verified on",len(values)**5,"sets of five samples")
