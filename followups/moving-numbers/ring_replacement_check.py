"""Same output noise, two ways of applying the heading rule."""
from fractions import Fraction as F
from itertools import product
from ring_four_signatures import donor, averages
from ring_hidden_family import family, CLASSES
from ring_replacement import replace, response


if __name__ == "__main__":
    for delta in (F(1,7),F(1,2),F(5,6)):
        cache = {}
        for s in (0,1):
            t = family(s)
            u = replace(t,delta)
            for i,j in product(range(5),repeat=2):
                # Forced refresh in the replacement branch.
                mass = tuple(sum(w for c,w in zip(CLASSES,u[i][j]) if c==z) for z in range(4))
                row = mass,(1-delta)*donor(t,1,i,j),(1-delta)*donor(t,1,j,i)
                assert cache.setdefault((CLASSES[i],CLASSES[j]),row)==row
        a,b = [averages(replace(family(s),delta),1,3,3,1)[0] for s in (1,0)]
        assert a-b==response(1,1,delta)!=0
    print("forced-refresh class equivalence and ordinary matching contrast verified")
