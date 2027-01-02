"""Count base paths on a ring and check a second table with no regrouping premise."""
from collections import Counter
from functools import lru_cache
from itertools import product
from fractions import Fraction as F
from ring_four_signatures import point, shortest
from ring_ordered_stack import ordered


@lru_cache(None)
def endings(s,h):
    if len(s)==1:
        return Counter({s[0]:int(h==0)})
    data = Counter()
    for i,x in enumerate(s):
        if h:
            for step in (-1,1):
                u = s[:i]+((x+step)%5,)+s[i+1:]
                data.update(endings(tuple(sorted(u)),h-1))
        for j,y in enumerate(s[:i]):
            if x==y:
                data.update(endings(s[:i]+s[i+1:],h))
    return data


if __name__ == "__main__":
    counts = endings((0,0,1,2,3),3)
    assert counts[2]==26 and counts[3]==1
    t = tuple(tuple(point(3,u) for u in row) for row in ((0,1,2),(1,0,1),(2,1,0)))
    assert ordered(3,shortest(t,F(3,7)))==t
    print("counts ending on each site",sorted(counts.items()),"and second recovery passed")
