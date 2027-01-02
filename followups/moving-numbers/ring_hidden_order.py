"""An ordered table and its unordered kernel."""
from itertools import combinations, product
from blind_comparison import BINARY

SWAPS = ((1, 2), (1, 3), (2, 3))
BITS = tuple(product(range(2), repeat=3))


def table(bits):
    t = [list(row) for row in BINARY]
    for (i, j), flip in zip(SWAPS, bits):
        if flip:
            t[i][j], t[j][i] = t[j][i], t[i][j]
    return tuple(tuple(row) for row in t)


def kernel(t):
    return tuple(tuple(sorted((t[i][j], t[j][i]))) for i, j in combinations(range(4), 2))


def multiply(t, a, b):
    return tuple(sum(u*v*t[i][j][k] for i, u in enumerate(a) for j, v in enumerate(b))
                 for k in range(4))


def defects(t):
    return [(a,b,c) for a,b,c in product(BINARY[0], repeat=3)
            if multiply(t, multiply(t,a,b), c) != multiply(t, a, multiply(t,b,c))]


def mixing(t):
    return all(all(any(column) for column in zip(*row)) for grid in (t,zip(*t)) for row in grid)


if __name__ == "__main__":
    w = (1,1,2,2)
    assert len({table(b) for b in BITS}) == 8
    for b in BITS:
        t = table(b)
        assert t[0] == tuple(row[0] for row in t) == BINARY[0]
        assert kernel(t) == kernel(BINARY)
        assert all(t[x][x] == BINARY[x][x] for x in range(4))
        for x,y in product(range(4), repeat=2):
            assert sum(a*v for a,v in zip(t[x][y],w)) == w[x]*w[y]
        bad = defects(t)
        assert len(bad) == (18 if b[0]!=b[1] else 12 if b[0]!=b[2] else 0)
        assert mixing(t) == (b[0]==b[1])
        print("flips, mixing, failures", "".join(map(str,b)), mixing(t), len(bad))
