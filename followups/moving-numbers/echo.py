"""Two jobs on one controlled graph."""
from itertools import chain, product
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
from bounded import edge_kick, integrate
from verify import EXAMPLE, SLOTS, mixed

Q = 24
U, V = EXAMPLE, ((2, 2),) * 4
graph, stages = mixed(*U)
N = len(graph.launch)
inputs = graph.ports[:8]
refs = graph.ports[8:10]
store = tuple(zip(inputs[0][8:16], inputs[0][24:32]))
clock = refs[0][8]
isolated = set(range(N)).difference(chain.from_iterable(graph.edges))
assert set(chain.from_iterable(store)) | {clock} <= isolated
assert graph.launch[clock] == 1
work = [i for i, t in enumerate(graph.level) if t > 1]
output = stages[-1]


def initial(a, b):
    # All initial increments follow job a. Only the offsets encode job b.
    x = [0] * N
    for (plus, minus), v in zip(store, chain.from_iterable(b)):
        x[plus], x[minus] = Q*v, -Q*v
    u = mixed(*a)[0].launch
    return [s-Q*v for s, v in zip(x, u)], x


def advance(p, x, cap=20):
    y = [2*b-a for a, b in zip(p, x)]
    for i, j in graph.edges:
        f = edge_kick(x[j]-x[i], Q, cap)
        y[i] += f
        y[j] -= f
    return x, y


def reload_sources(p, x, inverse=False, references_only=False):
    # Port representatives do not overlap the offset locations.
    if not references_only:
        for port, (plus, minus) in zip(inputs, store):
            h = p[port[0]] - x[port[0]]
            b = x[plus]
            # (h,b) -> (-b,h), or the inverse (b,-h).
            dh, db = (b-h, -h-b) if inverse else (-b-h, h-b)
            for i, sign in zip(port, SLOTS):
                p[i] += sign * dh
            for i, d in ((plus, db), (minus, -db)):
                p[i] += d
                x[i] += d
    for port in refs:
        h = p[port[0]] - x[port[0]]
        for i, sign in zip(port, SLOTS):
            p[i] -= 2 * sign * h


def control(p, x, mode="normal", inverse=False):
    # No step counter, phase register, saved trajectories or job arguments.
    if {p[clock], x[clock]} == {5*Q, 6*Q} and mode != "no echo":
        return x, p, "E"
    if x[clock] == 0 and mode != "echo only":
        reload_sources(p, x, inverse, mode == "refs only")
        return p, x, "L"
    return p, x, ""


def answer(job):
    def conv(a, b):
        return a[0]*b[0]+a[1]*b[1], a[0]*b[1]+a[1]*b[0]
    a, b, c, d = job
    return conv(tuple(i+j for i, j in zip(conv(a, b), c)), d)


def encoded(pair):
    return [Q*v*s for v in pair for s in SLOTS]


def read(x):
    return [x[i] for port in output for i in port]


def differences(state, expected):
    return sum(a != b for u, v in zip(state, expected) for a, b in zip(u, v))


def compare_to_original(job, offset, samples):
    # Independent full snapshots from the unmodified bounded simulator.
    g, _ = mixed(*job)
    original = list(integrate(g.launch, g.edges, Q, 20))
    assert len(original) == len(samples) == 6
    for (vector, _), row in zip(original, samples):
        assert [v+d for v, d in zip(vector, offset)] == row


def trial(a, b, mode="normal", compare=False):
    if mode == "late":
        assert b == ((0,0),)*4
    start = initial(a, b)
    p, x = [v[:] for v in start]
    if mode == "clock +1":
        p[clock] += 1
        x[clock] += 1
        start = p[:], x[:]
    events, readings, samples = [], [], []
    for n in range(1, 23):
        # Changes here are faults in the test harness, never part of normal operation.
        cap = 19 if mode == "cap 19" or (mode == "return 19" and 7 <= n <= 11) else 20
        p, x = advance(p, x, cap)
        if compare:
            samples.append(x[:])
        if n in (6, 17):
            readings.append(read(x))
        if n == 6 and mode == "late":
            # External choice and one additive load after observing the answer.
            b = V if readings[0] == encoded((6,4)) else ((-1,0),(2,-2),(1,1),(-2,1))
            for (plus, minus), v in zip(store, chain.from_iterable(b)):
                for row in (p, x):
                    row[plus] += Q*v
                    row[minus] -= Q*v
            start = initial(a, b)  # Comparison target only, never fed to the motion.
        if n == 6 and mode == "balanced fault":
            x[0] += 1
            x[16] -= 1
        if n == 11:
            uncleared = sum(p[i] != 0 or x[i] != 0 for i in work)
            if mode in ("normal", "late", "cap 19", "refs only", "echo only"):
                assert all(r == 2*s-t and y == s
                           for r, y, t, s in zip(p, x, *start))
        p, x, event = control(p, x, mode)
        if event:
            events.append(event + str(n))
        assert sum(x) == sum(p) == sum(start[1])
        if n == 11:
            mismatches = differences((p, x), initial(b, a))
    final = differences((p, x), start)
    if mode in ("normal", "late", "cap 19"):
        assert events == ["E6", "L11", "E17", "L22"]
        assert (uncleared, mismatches, final) == (0, 0, 0)
    if mode in ("normal", "late"):
        assert readings == [encoded(answer(a)), encoded(answer(b))]
    if compare:
        compare_to_original(a, start[1], samples[:6])
        compare_to_original(b, initial(b, a)[1], samples[11:17])
    return readings, events, (uncleared, mismatches, final)


def test_inverse():
    # Off-code states exercise both orientations of the trigger and its inverse.
    rng = Random(80031)
    for old, now in [(120,144), (144,120), (123,0), (0,0), (24,48)]:
        p, x = ([rng.randint(-3000, 3000) for _ in range(N)] for _ in range(2))
        p[clock], x[clock] = old, now
        before = p[:], x[:]
        p, x, event = control(p, x)
        p, x, again = control(p, x, inverse=True)
        assert event == again and (p, x) == before


def main():
    print("sites, edges, work sites, isolated", N, len(graph.edges), len(work), len(isolated))
    print("clock", clock, "offset pairs", store)
    test_inverse()
    print("off-code control inverse tests passed", 5)
    trial(U, V, compare=True)
    print("U then V matched every site in both six-step published runs after removing offsets")
    for a in (U, V):
        reads, _, counts = trial(a, ((0,0),)*4, "late")
        print("choice after observing first answer, grid readings", [tuple(row[::36]) for row in reads],
              "errors at handoff and return to preloaded state", counts[1:])
    samples = [(a, (2,1), (1,1), (0,0)) for a in product(range(-2,3), repeat=2)]
    rng = Random(8031)
    for a in samples:
        b = tuple((rng.randint(-2,2), rng.randint(-2,2)) for _ in range(4))
        trial(a, b)
    print("zero first answer then seeded second jobs, exact handoffs and returns", len(samples))
    print("U then V except echo-only and refs-only, which start without offsets")
    print("grid readings at 6 and 17 | wrong second output slots / 72 | uncleared work sites at 11")
    print("| wrong entries at 11 vs V then U, at 22 vs start (each / 2344) | triggers")
    for mode in ("normal", "cap 19", "no echo", "balanced fault", "return 19", "clock +1",
                 "echo only", "refs only"):
        b = ((0,0),)*4 if mode in ("echo only", "refs only") else V
        reads, events, counts = trial(U, b, mode)
        target = {"echo only": (-6,-4), "refs only": (-2,0)}.get(mode, answer(V))
        wrong = sum(i != j for i,j in zip(reads[1], encoded(target)))
        print(mode, [tuple(row[::36]) for row in reads], "|", wrong, "|", counts[0],
              "|", counts[1:] if b == V else ("n/a", counts[2]), "|", *events)
        if mode in ("echo only", "refs only"):
            assert wrong == 0
        if mode == "refs only":
            assert counts[2] == 0
        if mode == "cap 19":
            assert reads[1] == encoded((0,0))
        if mode in ("no echo", "balanced fault", "return 19", "clock +1"):
            assert wrong and all(counts)
        if mode in ("no echo", "clock +1"):
            assert not events


if __name__ == "__main__":
    main()
