"""Four-particle half-replacement oracle. Include choices made after observing the first branch."""
from fractions import Fraction as F
from itertools import product
from ring_hidden_family import family
from ring_replacement import replace
from ring_four_signatures import donor
from ring_affinity import necessary


def oracle(first,t,x,y,z):
    r = first[x][y]
    reuse = sum(r[u] for u in {x,y})
    a = sum(w*donor(t,1,u,z) for u,w in enumerate(r) if u not in (x,y))
    b = sum(w*donor(t,1,z,u) for u,w in enumerate(r) if u not in (x,y))
    return reuse,a,b,1-reuse-a-b


def bounds(delta=F(1,2),second=F(1,2)):
    a,b = [replace(family(s),delta) for s in (0,1)]
    c,d = [replace(family(s),second) for s in (0,1)]
    k = {}
    for x,y,z in product(range(5),repeat=3):
        u,v = oracle(a,c,x,y,z),oracle(b,d,x,y,z)
        if u!=v:
            assert min(x,y)>=3 and z in (1,2)
            k[x,y,z]=necessary(u,v)
    return k


if __name__=="__main__":
    d = bounds()
    for v in d:
        print("pair, next name, necessary launches",*v,d[v])
    print("lower bound across protocols",min(d.values()))

    assert min(d.values())==202112
    free = bounds(F(0),F(1))
    print("lower bound with changing probability",min(free.values()))
    assert min(free.values())==13783
