"""Build crossing histories by individual moves and mergers, with no binomial formula."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb
from ring_middle_stack import coefficient,compositions


@lru_cache(None)
def enumerate_cross(left,center):
    # left=0 means the crossing lineage has entered the middle.
    if not center and left==0:
        return Counter({():1})
    out = Counter()
    if left:
        for sizes,m in enumerate_cross(left-1,center).items():
            out[sizes] += m*(comb(left,2) if left>1 else 1)
    else:
        for i,x in enumerate(center):
            for sizes,m in enumerate_cross(0,center[:i]+center[i+1:]).items():
                out[(x,)+sizes] += m
    for i,j in combinations(range(len(center)),2):
        a = center[:i]+center[i+1:j]+center[j+1:]+(center[i]+center[j],)
        out.update(enumerate_cross(left,tuple(sorted(a))))
    return out


if __name__ == "__main__":
    for m in (1,2,3):
        for k in range(1,7):
            assert enumerate_cross(m,(1,)*k)==Counter({s:coefficient(m,s) for s in compositions(k)})
    print("ordered block sizes verified through six central particles")
