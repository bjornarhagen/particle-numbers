"""Literal reactions in each chamber and all interleavings by paired snapshots."""
from itertools import product
from functools import lru_cache
from contact_reduction import contact
from one_view import prepare, observe, weight


@lru_cache(None)
def reachable(x):
    states={x}
    stack=[x]
    ends=set()
    while stack:
        y=stack.pop()
        children=[z for h in (0,2) if (z:=contact(y,h,h)) is not None]
        if not children:
            ends.add(y)
        for z in children:
            if z not in states:
                states.add(z)
                stack.append(z)
    assert len(ends)==1
    return {weight(y) for y in states},weight(ends.pop()),len(states)


if __name__=="__main__":
    products=readings=cases=0
    for x in product(range(3),repeat=4):
        W=weight(x)
        banks=[reachable(z) for z in prepare(x)]
        final=tuple(y for vals,y,n in banks)
        assert observe(W,final)==x
        nstates=1
        for vals,y,n in banks:
            nstates*=n
        products+=nstates
        for now in product(*(vals for vals,y,n in banks)):
            assert observe(W,now)==(x if now==final else None)
            readings+=1
        cases+=1
    print("samples, state combinations and distinct reading tuples per input summed",cases,products,readings)
