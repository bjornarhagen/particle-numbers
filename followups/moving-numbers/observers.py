"""First six ticks for a finite launch box, using identical-site groups."""
from collections import Counter
from itertools import product, combinations
import numpy as np
from bounded import mixed, edge_kick, integrate
from verify import SLOTS

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

BOX = tuple(product(range(-2, 3), repeat=2))
ZERO = (0, 0)
OLD = (392, 460)


def group_graph():
    g, _ = mixed(ZERO, ZERO, ZERO, ZERO)
    adj = [[] for _ in g.launch]
    for i, j in g.edges:
        adj[i].append(j)
        adj[j].append(i)
    # At launch split by coordinate and multiplier. Later sites start at rest.
    # Refine until all members of a class see the same neighbor counts.
    colors = [(1, i//36, SLOTS[i % 36]) if t == 1 else (t,)
              for i, t in enumerate(g.level)]
    while True:
        ids = {}
        classes = []
        for i, c in enumerate(colors):
            key = (c, tuple(sorted(colors[j] for j in adj[i])))
            classes.append(ids.setdefault(key, len(ids)))
        if classes == colors:
            break
        colors = classes
    sites = [colors.index(k) for k in range(len(ids))]
    rows = [Counter(colors[j] for j in adj[i]) for i in sites]
    assert all(rows[colors[i]] == Counter(colors[j] for j in adj[i])
               for i in range(len(colors)))
    return g, adj, colors, sites, rows


def simulate(graph, inputs, cap=20, times=(6,)):
    g, adj, colors, sites, rows = graph
    # Columns of inputs are A0,A1,B0,B1,C0,C1,D0,D1,R,S.
    x = np.zeros((len(sites), len(inputs)), dtype=np.int64)
    v = np.zeros_like(x)
    for k, i in enumerate(sites):
        if g.level[i] == 1:
            v[k] = 24*SLOTS[i % 36]*inputs[:, i//36]
    L = 24*cap
    table = np.array([edge_kick(z, 24, cap) for z in range(-L, L+1)])
    for tick in range(1, max(times)+1):
        if tick > 1:
            for i, row in enumerate(rows):
                for j, count in row.items():
                    if j <= i:
                        continue
                    kick = table[np.clip(x[j]-x[i], -L, L)+L]
                    v[i] += count*kick
                    v[j] -= rows[j][i]*kick
        x += v
        if tick in times:
            yield x.copy()


def cases(box=BOX, ds=(ZERO,)):
    return np.array([a+b+c+d+(1, 1) for a,b,c,d in product(box, box, box, ds)],
                    dtype=np.int64)


def distinct_per_context(data):
    by_a = data.reshape(len(data), 25, 625).transpose(2, 1, 0)
    return Counter(len(set(map(tuple, group))) for group in by_a)


def lookup(data, labels):
    keys = {}
    for a, row in zip(labels, data.T):
        keys.setdefault(tuple(row), set()).add(a)
    return (len(keys), sum(len(v) > 1 for v in keys.values()), max(map(len, keys.values())))


def uniform(data, labels):
    order = np.lexsort(data)
    ordered = data[:, order]
    return not np.any((labels[order[1:]] != labels[order[:-1]]) &
                      np.all(ordered[:,1:] == ordered[:,:-1], axis=0))


THREE = (360, 361, 436)


def swap_check(graph):
    """Swap A and B. Relabel only the two sources and their first mixers."""
    g, adj, colors, sites, rows = graph
    perm = list(range(len(g.launch)))
    for i in range(72):
        perm[i], perm[i+72] = i+72, i
    # Match by the transformed neighborhoods, preserving the receiver.
    mixers = list(range(360, 392)) + list(range(428, 460))
    by_row = {}
    for i in mixers:
        by_row.setdefault(tuple(sorted(adj[i])), []).append(i)
    for i in mixers:
        perm[i] = by_row[tuple(sorted(perm[j] for j in adj[i]))].pop()
    assert sorted(perm) == list(range(len(perm)))
    assert all(sorted(perm[j] for j in adj[i]) == sorted(adj[perm[i]])
               for i in range(len(perm)))
    assert all(perm[i] == i for i, t in enumerate(g.level) if t >= 3)
    return sum(i != j for i, j in enumerate(perm))


def lower_bound(graph, last):
    # A failure on C=0 suffices. Identify duplicate and sign-reversed columns
    # only on this restricted table, where they give identical distinctions.
    g, adj, colors, sites, rows = graph
    sub = last[:, 12::25]
    labels = np.arange(625)//25
    choices = {}
    for k, i in enumerate(sites):
        if g.level[i] > 1:
            key = min(sub[k].tobytes(), (-sub[k]).tobytes())
            choices.setdefault(key, k)
    trials = 0
    for i, j in combinations(choices.values(), 2):
        assert not uniform(sub[[i, j]], labels)
        trials += 1
    assert trials > 0
    print("nonlaunch classes up to sign on C=0", len(choices), "pairs ruled out", trials)


def margin(triple, labels):
    # Work with unique ordered triples paired with the A label.
    compact = np.unique(np.vstack([triple, labels]).T, axis=0)
    y, a = compact[:, :3], compact[:, 3]
    delta = abs(y[:, None] - y[None, :]).max(axis=2)
    delta[a[:, None] == a[None, :]] = np.iinfo(np.int64).max
    i, j = np.unravel_index(delta.argmin(), delta.shape)
    print("closest readings", y[i], BOX[a[i]], y[j], BOX[a[j]])
    return delta[i, j]


def run():
    graph = group_graph()
    g, adj, colors, sites, rows = graph
    print("sites", len(g.launch), "isolated", sum(not v for v in adj), "groups", len(sites))
    print("swap moves", swap_check(graph), "sites")
    inputs = cases()
    early, late = simulate(graph, inputs, times=(2, 6))
    labels = np.arange(len(inputs))//625
    before = late[[colors[i] for i in OLD]]
    profile = distinct_per_context(before)
    print("old counts: distinguishable A -> settings", sorted(profile.items()))
    assert profile == {25: 400, 13: 100, 11: 100, 1: 25}
    assert lookup(before, labels) == (377, 377, 25)
    lower_bound(graph, late)
    ids = [colors[i] for i in THREE]
    initial = early[ids]
    triple = late[ids]
    # Read A from early motion. Scale 24, with a factor of two for a sum.
    a0 = initial[0]+initial[1]
    a1 = a0+2*(initial[2]-initial[0])
    assert np.array_equal(np.column_stack((a0, a1)), 48*inputs[:, :2])
    assert lookup(triple, labels) == (353, 0, 1)
    assert uniform(triple, labels)
    assert np.all(triple.reshape(3, 625, 25) == triple[:, ::25, None])
    print("launch cases", len(inputs), "three-site readings", lookup(triple, labels)[0])
    assert margin(triple, labels) == 564
    print("maximum independent integer reading error", 281)
    # One scalar dictionary after changing the sign of the middle observation.
    orient = np.array([[1], [-1], [1]])
    z, pulse = triple*orient, initial*orient//24
    pairs = np.unique(np.array([z.ravel(), pulse.ravel()]), axis=1)
    m, v = pairs
    assert len(m) == 38 and len(set(m)) == 38
    table = dict(zip(m, v))
    assert all(table[i] == j for i, j in zip(z.ravel(), pulse.ravel()))
    smallest = next(n for n in range(1, 513) if uniform((m % n)[None], v))
    print("shared table size", len(table), "first working residue modulus", smallest)
    assert smallest == 161
    print("two active launch sites", lookup(late[[colors[0], colors[36]]], labels))
    # Compare complete ungrouped integer motion at all sites on selected launches.
    for k in (0, 11, 29, 62, 103, 923, 2027, 7812, 11209, 15624):
        a, b, c, d = np.split(inputs[k, :8], 4)
        direct, _ = mixed(*[tuple(map(int, x)) for x in (a, b, c, d)])
        assert direct.edges == g.edges
        for t, (x, _) in enumerate(integrate(direct.launch, direct.edges, 24, 20), 1):
            if t in (2, 6):
                expected = early if t == 2 else late
                assert np.array_equal(x, expected[colors, k])
    print("ten direct cross-checks at both times passed")


if __name__ == "__main__":
    run()
