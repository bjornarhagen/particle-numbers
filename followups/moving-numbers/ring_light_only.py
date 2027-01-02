"""Fair heading arithmetic with a single reference light, no heavy stock."""
from itertools import product
from fractions import Fraction as F
from blind_comparison import I,plus,mul
from ring_triple_stock import prepare,candidates,observe_packet


def reflect(x):
    return x[0],x[1],x[3],x[2]


def read(x):
    obs=observe_packet(prepare(x,2,I))
    result=candidates(obs,2,I)
    assert set(result)=={x,reflect(x)}
    return result[-1]


def h(x):
    return x[2]-x[3]


def align(x,y):
    u,v=read(x),read(y)
    if h(u)*h(v):
        w,r,s,_=observe_packet(plus(plus(x,y),I))
        count=sum(u)+sum(v)
        heavy=sum(u[2:])+sum(v[2:])
        gap2=heavy**2+8*s/(count-1)
        if gap2!=(h(u)+h(v))**2:
            v=reflect(v)
        assert gap2==(h(u)+h(v))**2
    return u,v


if __name__=="__main__":
    population=list(product(range(3),repeat=4))
    for x,y in product(population,repeat=2):
        u,v=align(x,y)
        assert (u,v) in ((x,y),(reflect(x),reflect(y)))
        for f in (plus,mul):
            assert f(u,v) in (f(x,y),reflect(f(x,y)))
    print("pairs",len(population)**2)
    for y in ((2,0,1,0),(2,0,0,1)):
        u,v=align((2,0,1,0),y)
        print("sum and product",plus(u,v),mul(u,v))
