"""Exhaustively decode perturbed unit words and check the near-silence control."""
from fractions import Fraction as Q
from itertools import product
from moments import at, response
from triples import dot, launch
from comparison import direct, envelope


if __name__ == "__main__":
    count=0
    for side in (-1,1):
        for w in product((-1,0,1),repeat=3):
            p=launch(w,1,side)
            for err in product((-1,1),repeat=3):
                data = [at(p,Q(i+1,4))+Q(h,60) for i,h in enumerate(err)]
                assert tuple(round(dot(row,data)) for row in direct(side))==w
                count+=1
    print("direct perturbation corners",count)
    for n in (1,2,11,100):
        g,h = (launch((0,1,0),n,s) for s in (-1,1))
        c,w = response(g,h)
        assert c==0 and w==(0,0,0,Q(1,512*(105*n)**2),0)
        assert envelope/Q(n**6)<Q(29,10**12*n**6)
    print("four capacities checked")
