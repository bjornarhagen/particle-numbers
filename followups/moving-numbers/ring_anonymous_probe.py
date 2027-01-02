"""Read the probability of equality through an asymmetric merge, without a name detector."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import ceil
from ring_hidden_family import family
from ring_affinity import exp_bracket
from ring_named_probe import bit_error


def signal(t,a,b):
    i,j = a
    k,l = b
    return sum(x*y for x,y in zip(t[i][j],t[k][l]))/2


def enough(x,y):
    assert 0<x<y<F(1,2)
    e = F(1,10**8)
    gap = (y-x)/2-e
    assert gap>0 and exp_bracket(F(4606,1000))[0]>100
    return ceil(F(4606,1000)*2*y*(1-y)/gap**2)


if __name__=="__main__":
    assert bit_error()<F(1,10**8)
    pairs = list(combinations_with_replacement(range(1,5),2))
    t,u = family(0),family(1)
    gaps = [abs(signal(t,a,b)-signal(u,a,b)) for a,b in product(pairs,repeat=2)]
    assert max(gaps)==F(1,200)
    for b in ((3,4),(1,3)):
        a = (3,4)
        x,y = [signal(v,a,b) for v in (t,u)]
        print("two pairs",a,b,"ideal probabilities",x,y,
              "threshold",(x+y)/2,"sufficient launches",enough(x,y))
