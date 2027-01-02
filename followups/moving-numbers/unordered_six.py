"""Construct a fair common trace in the six-weight model for every unordered mask."""
from itertools import combinations_with_replacement, product
from six_receiver import collide
from weight_cost import SIX, WEIGHTS
from three_readings import coords


def cycle(mask):
    for j,k in sorted(mask):
        if j:
            yield j,k
            if j!=k:
                yield k,j
    for j,k in sorted(mask):
        if not j:
            yield j,k
            if j!=k:
                yield k,j


def run(mask,x,y):
    for _ in range(8):
        old=x,y
        for j,k in cycle(mask):
            a=collide(x,j,k)
            b=collide(y,j,k)
            assert (a is None)==(b is None)
            if a is not None:
                x,y=a,b
                assert coords(WEIGHTS,x)[:3]==coords(WEIGHTS,y)[:3]
        for before,after in zip(old,(x,y)):
            assert all(r>=s for r,s in zip(after[1:],before[1:]))


if __name__=="__main__":
    pairs=list(combinations_with_replacement(range(4),2))
    for bits in product((0,1),repeat=10):
        m={e for bit,e in zip(bits,pairs) if bit}
        run(m,(4,5,4,4),(4,4,5,4))
    print("common histories",2**len(pairs))
