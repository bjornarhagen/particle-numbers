"""Exact check of the fixed-point envelopes on smaller packets and probe identity on all cases."""
from itertools import product
from blind_comparison import B, C
from change_stock import mass
from fresh_splits import cases
from probe_cost import prep, law, UNIT


if __name__=="__main__":
    total=0
    for w in (11,12):
        for x,y in cases(w):
            for i,a,b,c in (x,y):
                for sign,ref in ((1,B),(-1,C)):
                    for name in ("right","shift","left"):
                        u=i-a+(name=="shift")
                        _,_,p,q=prep((i,a,b,c),name,ref)
                        expected=(b-c)+sign*(i+a-b-c) if name=="left" else sign*u
                        assert p-q==expected
                        total+=1
    print("probe identities",total)
    small=0
    for x in product(range(2),repeat=4):
        for name in ("right","shift","left"):
            p=law(x,name)
            a,b=[mass(prep(x,name,j),2) for j in (B,C)]
            for l,r,s in zip(p,a,b):
                assert l<=UNIT*(r+s)/2<=l+UNIT-sum(p)
            small+=1
    print("exact probability envelopes",small)
