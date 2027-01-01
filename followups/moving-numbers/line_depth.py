"""Search a relaxation with unrestricted mixing of provenance at each pair."""
from functools import lru_cache


@lru_cache(None)
def matchings(n):
    if n<=1:
        return [()]
    return [tuple(1+i for i in a) for a in matchings(n-1)]+[
        (0,)+tuple(2+i for i in a) for a in matchings(n-2)]


def fastest(length):
    start=(1,)+(0,)*(length-1)+(2,)
    frontier={start}
    for t in range(length+2):
        if any(f[0]&2 and f[-1]&1 for f in frontier):
            return t
        future=set()
        for f in frontier:
            for row in matchings(len(f)):
                g=list(f)
                for i in row:
                    g[i]=g[i+1]=f[i]|f[i+1]
                future.add(tuple(g))
        frontier=future
    raise AssertionError


if __name__=="__main__":
    lower=[fastest(k) for k in range(1,13)]
    assert lower==[1,3,3,5,5,7,7,9,9,11,11,13]
    print("bidirectional influence, distances 1 through 12",lower)
