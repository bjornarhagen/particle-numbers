"""Stream explicit configurations and enumerate every incoming bit at one site."""
from itertools import product
from collections import Counter
from ring_lattice_state import macro, square
from fractions import Fraction as F


def stream(grid):
    out = {}
    for i,j in grid:
        out[i,j] = tuple(grid[(i-dx)%4,(j-dy)%4][k] for k,(dx,dy) in
                         enumerate(((1,0),(-1,0),(0,1),(0,-1))))
    return out


if __name__=="__main__":
    sites = list(product(range(4),repeat=2))
    a = {z:(1,1,0,0) for z in sites}
    b = {(i,j):(j%2,1-j%2,i%2,1-i%2) for i,j in sites}
    for field in [a,b]:
        assert stream(field)==field
        assert set(map(sum,field.values()))=={2}
        assert tuple(map(sum,zip(*(macro(s) for s in field.values()))))==(32,0,0)
    for z in sites:
        assert len(square(b[z],F(1,2)))==1
    hist = Counter()
    sources = [(3,0),(1,0),(0,3),(0,1)]
    for events in product(*[square(a[z],F(1,2)) for z in sources]):
        updated = a.copy()
        updated.update(zip(sources,events))
        hist[sum(stream(updated)[0,0])] += 1
    assert [hist[i] for i in range(5)]==[1,4,6,4,1]
    assert sum(v*(i-2)**2 for i,v in hist.items())==16
    print("site counts out of 16",sorted(hist.items()),"reference field stays at two")
