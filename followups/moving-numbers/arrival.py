"""Experimental first arrival reader. Run with assertions and NumPy."""
from collections import Counter
from itertools import combinations, product

import numpy as np

from bounded import integrate, mixed
from observers import group_graph, simulate
from twins import I, TERMS


PICK = (360, 361, 439, 368)
EXTRA = 362


def read(positions):
    """An armed one-shot receiver. Call only until the first delivery."""
    pulses = [(z+12)//24 for z in positions]
    a, b, c, d = pulses[:4]
    if not any(pulses):
        return None
    if (b-a) % 2:
        raise ValueError("Inconsistent pulses")
    b0 = (b-a)//2+1
    a1 = b0+1-c
    return ((a+b)//2, a1, b0, a1+1-d)


def patterns(radius):
    return np.array(list(product(range(-radius, radius+1), repeat=4)),
                    dtype=np.int64)


def ideal(ab):
    return np.array([s*ab[:,i]+t*ab[:,j]+r for i,j,s,t,r in TERMS])


def survey():
    # Check injectivity over both boxes, using radix 15 for pulses in [-7,7].
    outcomes = Counter()
    small = ideal(patterns(2))
    large = ideal(patterns(3))
    good = []
    for ids in combinations(range(16), 4):
        def classify(p):
            z = p[list(ids)]
            code = np.array([1,15,225,3375]) @ z
            if len(np.unique(code)) != len(code):
                return "collides"
            return "silent" if np.any(code == 0) else "ready"
        x, y = classify(small), classify(large)
        outcomes[x, y] += 1
        if x == "ready":
            good.append(tuple(I[i] for i in ids))
        assert y != "ready"
    assert tuple(sorted(PICK)) in good
    print("Four-row sets, radius two and three", dict(outcomes))
    return good


def arrivals(radius, sites):
    ab = patterns(radius)
    launches = np.column_stack((ab, np.zeros_like(ab), np.ones_like(ab[:, :2])))
    graph = group_graph()
    idx = [graph[2][i] for i in sites]
    expected = 24*ideal(ab)[[I.index(i) for i in sites]]
    # First-arrival thresholds. Test the boundary and the published limit.
    for h in (2*radius, 20):
        x, y = simulate(graph, launches, h, (1,2))
        assert not np.any(x[idx])
        assert np.array_equal(y[idx], expected)
    for z, raw in zip(ab, expected.T):
        assert read(raw) == tuple(z)
        for error in product((-11,11), repeat=len(sites)):
            assert read(raw+error) == tuple(z)
    assert read([11]*len(sites)) is None
    print("Radius", radius, "sites", sites, "launches", len(ab),
          "minimum peak", int(abs(expected).max(axis=0).min()))


def original(z, h=20, refs=(1,1), ticks=2):
    g, _ = mixed(tuple(z[:2]), tuple(z[2:]), (1,-1), (-1,2), refs)
    return [[x[i] for i in PICK+(EXTRA,)] for x,_ in
            integrate(g.launch, g.edges, 24, h, ticks)]


def controls():
    for z in [(0,0,0,0), (0,2,1,2), (0,2,1,3), (-2,1,1,-1)]:
        x, y = original(z)
        assert read(x) is None
        assert read(y) == z
        print("Input", z, "second tick", y)
    near = original((0,2,1,2))[1][:4]
    assert near == [0,0,0,24]
    # Halfway to this launch from a silent sensor. Errors of 12 can coincide.
    assert [a+e for a,e in zip(near,(0,0,0,-12))] == [0,0,0,12]
    assert read(original((0,2,1,3))[1][:4]) is None
    assert read(original((0,0,0,0), refs=(0,1))[1]) is None
    for gap in (0,1,17,1000):
        quiet = [[0]*4]*(gap+1)
        for z in ((0,0,0,0), (0,2,1,2)):
            wave = quiet + [original(z)[1][:4]]
            assert [v for p in wave if (v := read(p)) is not None] == [z]
    print("Delay, missing reference and minimum signal controls passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    survey()
    arrivals(2, PICK)
    arrivals(3, PICK+(EXTRA,))
    controls()
