"""Exhaust every commutative deterministic product on four names with a fixed unit."""
from itertools import product, combinations_with_replacement
from collections import Counter
from ring_count_components import components
from ring_four_signatures import point


if __name__=="__main__":
    I = range(4)
    pairs = list(combinations_with_replacement(I[1:],2))
    sizes = Counter()
    for outputs in product(I,repeat=len(pairs)):
        t = [[max(i,j) for j in I] for i in I]
        for (a,b),z in zip(pairs,outputs):
            t[a][b] = t[b][a] = z
        if any(t[t[i][j]][k]!=t[i][t[j][k]] for i,j,k in product(I,repeat=3)):
            continue
        T = [[point(4,k) for k in row] for row in t]
        observed = [s for s,c in components(T)]
        direct = []
        for a,b,c in product((0,1),repeat=3):
            v = (1,a,b,c)
            if all(v[t[i][j]]==v[i]*v[j] for i in I for j in I):
                direct.append(tuple(i for i in I if v[i]))
        assert sorted(observed)==sorted(direct)
        sizes[len(direct)] += 1
    print("deterministic tables by number of readings",sorted(sizes.items()))
