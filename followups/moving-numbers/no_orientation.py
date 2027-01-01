"""Classes of all unordered subsets of the four-species table."""
from itertools import combinations_with_replacement, product
from collections import Counter
from contact_reduction import contact, rank

cells=tuple(combinations_with_replacement(range(4),2))
mixed={(1,2),(1,3),(2,3)}


def masks():
    for bits in product((0,1),repeat=len(cells)):
        yield {c for bit,c in zip(bits,cells) if bit}


def kind(mask):
    if mixed & mask:
        return "mix"
    n=len(mask & {(2,2),(3,3)})
    return ("fixed","one","trit")[n]


def children(mask,x):
    return {y for edge in mask for i,j in (edge,edge[::-1])
            if (y:=contact(x,i,j)) is not None}


if __name__=="__main__":
    groups=Counter()
    tests=0
    for mask in masks():
        t=kind(mask)
        groups[t]+=1
        if t in ("mix","trit"):
            step=1 if t=="mix" else 3
            for e in range(-3,4):
                x=7,7,7+e,7-e
                y=7,7,7+e+step,7-e-step
                assert children(mask,x)&children(mask,y)
                tests+=1
    print("masks",sorted(groups.items()),"mergers",tests)
    assert groups==dict(mix=896,fixed=32,one=64,trit=32)
