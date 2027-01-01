"""Construct an explicit indistinguishable report or exclude every smaller one."""
from itertools import product
from one_view import drops
from one_view_damage import deficit


def reports(z,e):
    return {tuple(a+d for a,d in zip(z,eps)) for eps in product(range(-e,e+1),repeat=4)
            if sum(map(abs,eps))<=e and all(a+d>=0 for a,d in zip(z,eps))}


if __name__=="__main__":
    for g in range(1,5):
        x=drops((0,0,g,0))
        y=drops((0,0,0,g))
        p=tuple(min(a,b) for a,b in zip(x,y))
        assert deficit(y,x)==2*g
        assert reports(p,g)&reports(y,g)
        assert not (reports(p,g-1)&reports(y,g-1))
        print("scale, ambiguous prefix, complete other, common report",g,p,y,
              min(reports(p,g)&reports(y,g)))
    assert drops((0,0,0,1))==(0,1,3,2)
    print("unscaled missed-transfer example",drops((0,0,1,0)),drops((0,0,0,1)))
