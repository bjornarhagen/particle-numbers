"""Explore all products and additions on pairs of packets sharing a weight."""
from itertools import product
from integer_memory import ordered
from mixing_reader import act


def value(x):
    return x[0]+2*sum(x[1:])


if __name__=="__main__":
    T=ordered(2)
    packets=list(product(range(4),repeat=3))
    same=[(x,y) for x,y in product(packets,repeat=2) if value(x)==value(y)]
    for x,y in same:
        for a,b in same:
            assert value(act(T,x,a))==value(act(T,y,b))
            assert value(tuple(map(sum,zip(x,a))))==value(tuple(map(sum,zip(y,b))))
    print("paired programs tested per gate",len(same)**2)
    x,y=(2,3,0),(2,2,1)
    assert value(x)==value(y)==8
    assert value((x[1],x[0],x[2]))==7
    assert value((y[1],y[0],y[2]))==8
    print("exchange then read",7,8)
