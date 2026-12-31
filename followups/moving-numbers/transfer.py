"""Tests after selecting the three observers. Run beside observers.py."""
from observers import BOX, THREE, cases, group_graph, simulate, lookup, uniform
import numpy as np
from itertools import product


def score(title, readings, inputs, table):
    labels = [tuple(map(int, pair)) for pair in inputs[:, :2]]
    seen, ambiguous, maximum = lookup(readings, labels)
    hits = [table.get(tuple(row)) for row in readings.T]
    wrong = sum(v is not None and v != label for v, label in zip(hits, labels))
    unknown = hits.count(None)
    print(title, len(labels), "distinct", seen, "ambiguous", ambiguous,
          "frozen right wrong unknown", len(labels)-wrong-unknown, wrong, unknown)
    return wrong, unknown, ambiguous


def main():
    graph = group_graph()
    ids = [graph[2][i] for i in THREE]
    u = cases()
    sample = u[::25].copy()
    sample[:, 4:6] = 0
    readings = [x[ids] for x in simulate(graph, sample, times=(2, 3, 4, 5, 6))]
    labels = np.arange(625)//25
    table = {tuple(x): tuple(a[:2]) for x, a in zip(readings[-1].T, sample)}
    assert len(table) == 353
    for t, r in enumerate(readings, 2):
        print("own-tick decoder", t, uniform(r, labels))
        assert uniform(r, labels)
        score("tick "+str(t), r, sample, table)
    for cap in (18, 19, 20, 21, 22, 24):
        data = next(simulate(graph, u, cap))[ids]
        result = score("cap "+str(cap), data, u, table)
        if cap == 20:
            assert result == (0, 0, 0)
    for ref in (-1, 0, 2):
        changed = sample.copy()
        changed[:, 8] = ref
        data = next(simulate(graph, changed))[ids]
        score("reference "+str(ref), data, changed, table)
    changed = sample.copy()
    changed[:, 6:8] = np.tile(np.array(BOX), (25, 1))
    assert np.array_equal(next(simulate(graph, changed))[ids], readings[-1])
    wider = np.array([a+b+(0,0,0,0,1,1) for a in product(range(-3,4),repeat=2)
                      for b in BOX if max(map(abs,a)) == 3])
    score("outside A box", next(simulate(graph, wider))[ids], wider, table)
    for step in (1, 256, 512, 1024, 2048, 4096):
        r = (readings[-1]+step//2)//step
        print("round to grid", step, "ambiguous triples", lookup(r, labels)[1])


def joint():
    graph = group_graph()
    ids = [graph[2][i] for i in THREE]
    u = cases()
    labels = np.arange(len(u))//625
    union = {}
    for cap in (18, 19, 20, 21, 22, 24):
        for t, state in enumerate(simulate(graph, u, cap, (2, 3, 4, 5, 6)), 2):
            for code, label in zip(state[ids].T, labels):
                union.setdefault(tuple(map(int, code)), set()).add(int(label))
    failures = [(k, v) for k, v in union.items() if len(v) > 1]
    print("unknown time and limit", len(union), "ambiguous", len(failures))
    assert len(union) == 6425 and not failures
    # Hold the combined dictionary fixed at two intermediate force limits.
    for cap in (17, 23, 25):
        counts = [0, 0, 0]
        for state in simulate(graph, u, cap, (2, 3, 4, 5, 6)):
            for code, label in zip(state[ids].T, labels):
                match = union.get(tuple(code))
                counts[0 if not match else 1 if label in match else 2] += 1
        print("held out cap", cap, "unknown right wrong", *counts)


if __name__ == "__main__":
    main()
    joint()
