"""A complete unequal scalar trace can be a strict prefix of an equal one."""
from itertools import product
from contact_reduction import allowed, contact, end, cost
from blind_comparison import SIMPLE, coords, diff, linear, words


def projection(x):
    return coords(SIMPLE,x)[:3]


def twin(x):
    i,a,b,c=x
    assert b>=a
    return i,a,a,b+c-a


def successors(x):
    for i,j in sorted(allowed):
        y=contact(x,i,j)
        if y is not None:
            yield y


if __name__=="__main__":
    starts=edges=0
    for x in product(range(7),repeat=4):
        i,a,b,c=x
        if not (b>a and (c or a)):
            continue
        z=twin(x)
        assert projection(x)==projection(z) and diff(z)==0
        assert sum(cost(z))==sum(cost(x))+3*(b-a)
        options=set(successors(z))
        for y in successors(x):
            assert twin(y) in options
            edges+=1
        if x==end(x):
            assert options and z!=end(z)
        starts+=1
    print("unequal states, matched steps",starts,edges)
    pool=words(2,1)
    x=linear(pool["L"],pool["R"])
    assert twin(x)==linear(pool["L"],pool["L"])
    print("mismatch, match, steps",x,twin(x),sum(cost(x)),sum(cost(twin(x))))
