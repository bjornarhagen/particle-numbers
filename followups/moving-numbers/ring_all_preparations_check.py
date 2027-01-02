"""Label and heading outcomes enumerated separately, without the reduced oracle."""
from fractions import Fraction as F
from itertools import product
from ring_hidden_family import family
from ring_replacement import replace
from ring_donation_cost import law
from ring_all_preparations import oracle


def events(row,x,y):
    for u,z in enumerate(row):
        g = [i for i,t in enumerate((x,y)) if t==u] or [2]
        for i in g:
            yield i,u,z/len(g)


def join(a,b,x,y,z):
    d = [F(0)]*9
    for i,u,p in events(a[x][y],x,y):
        for j,_,q in events(b[u][z],u,z):
            d[3*i+j] += p*q
    assert sum(d)==1
    assert (sum(d[:6]),*d[6:])==oracle(a,b,x,y,z)
    return d


if __name__=="__main__":
    for e,f in [(F(1,2),F(1,2)),(0,0),(0,1),(1,1),(F(2,7),F(4,5))]:
        for x,y,z in product(range(5),repeat=3):
            a,b = [join(replace(family(s),e),replace(family(s),f),x,y,z) for s in (0,1)]
            assert a[:6]==b[:6]
            informative = min(x,y)>=3 and z in (1,2)
            assert abs(b[6]-a[6])==F(informative*f*(1-e),200)
            assert b[6]-a[6]==b[7]-a[7]
    for s in (0,1):
        t = replace(family(s),F(1,2))
        assert oracle(t,t,3,3,1)==law(s)
    print("625 joint branch comparisons, earlier special case recovered")
