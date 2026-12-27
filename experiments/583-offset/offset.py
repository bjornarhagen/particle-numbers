"""583. Frozen shifted moment with a threshold linear in absolute charge."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"source573.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"573-centroid"/"centroid.py"
SPEC = spec_from_file_location("source573", SOURCE)
moment = module_from_spec(SPEC)
SPEC.loader.exec_module(moment)
BEGIN = 824
END = 992
UNIT = 10**10
BLIND = -6185150000000


def cases():
    for n in (24, 30, 36, 42, 48, 54, 72):
        for i, (a, s, r) in enumerate(moment.source.CASES, 1):
            yield (n, i, 0, a, s, r)
            if n in (30, 42):
                for k, delta in enumerate((-1, 1), 1):
                    yield (n, i, k, a+delta, s, r)
                for k, delta in enumerate((-1, 1), 3):
                    yield (n, i, k, a, s+delta, r)


def solve(level, case):
    n, _, _, a, s, r = case
    m = moment.source.Invariants(level)
    rate = 128*level
    state = np.stack([m.launch((n, a, s, r, 1, sign)) for sign in (1, -1)], axis=1)
    step = moment.stepper(m, rate, 2)
    initial = [m.energy(state[:, i], 2) for i in (0, 1)]
    start = [moment.values(m, state[:, i], 0.)[1] for i in (0, 1)]
    assert all(q < 0 for q in start)
    qerr = 0.
    previous = 0
    rows = []
    for tick in range(BEGIN, END+1):
        for _ in range((tick-previous)*(rate//64)):
            step(state)
        row = []
        for i in (0, 1):
            y = state[:, i]
            m.sample(y, 2, initial[i], n)
            reading, charge = moment.values(m, y, tick/64)
            qerr = max(qerr, abs(charge/start[i]-1))
            row.extend(reading)
        rows.append(row)
        previous = tick
    assert max(m.balance, qerr) < 1e-5 and m.edge < 1e-7
    return np.array(rows), [m.balance, qerr, m.edge]


def height(n):
    # Rational H(n) in units of 10^-12.
    denominator = n*n*(54**2-30**2)
    numerator = -6187900000000*denominator + 5500000000*30**2*(54**2-n*n)
    return numerator, denominator


def summarize(key, group):
    h, d = height(key[0])
    pos, neg = zip(*group, strict=True)
    low, high = min(pos), max(neg)

    def count(cut, scale):
        return (sum(x*scale > cut for x in pos), sum(y*scale <= cut for y in neg),
                min(low*scale-cut, cut-high*scale)//scale)

    p, m, margin = count(h, d)
    x, y, blind = count(BLIND, 1)
    ordered = sum(a > b for a, b in group)
    return (*key, p, m, x, y, ordered, low, high, low-high, margin, blind)


def score(a, b, k):
    return 100*k-243*a+1012*b


def decisions(values, n):
    v = values.reshape(-1, 2, 3)
    scores = v[:, :, 2]-2.43*v[:, :, 0]+10.12*v[:, :, 1]
    h, d = height(n)
    return np.column_stack((scores > h/(d*1e12), scores > BLIND/1e12,
                            scores[:, 0] > scores[:, 1]))


def save():
    trials = []
    groups = {}
    largest = np.zeros(4)
    disagreements = np.zeros(5, dtype=int)
    for case in cases():
        low, first = solve(1, case)
        high, second = solve(2, case)
        delta = np.max(abs(high-low))
        assert delta < 1e-6
        largest = np.maximum(largest, [*np.maximum(first, second), delta])
        n, _, change = case[:3]
        diff = (decisions(low, n) != decisions(high, n)).sum(axis=0)
        disagreements += diff
        print("Fourier", case, delta, "decision changes", diff, flush=True)
        for tick, row in enumerate(high, BEGIN):
            values = tuple(round(x*UNIT) for x in row)
            pair = score(*values[:3]), score(*values[3:])
            trials.append((*case, tick, *values, *pair))
            groups.setdefault((n, change), []).append(pair)
    print("energy, charge, edge, refinement", largest, "decisions", disagreements)
    controls = []
    for key in sorted(groups):
        row = summarize(key, groups[key])
        print(*row)
        controls.append(row)
    assert len(trials) == 7605 and len(controls) == 15
    test = "den base change a signal reference tick Aplus Bplus Kplus Aminus Bminus Kminus Wplus Wminus"
    control = "den change plus minus blindplus blindminus ordered low high gap margin blindmargin"
    for name, header, records in (("tests.csv", test, trials), ("controls.csv", control, controls)):
        with (HERE/name).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(records)
        print(name, len(records))


if __name__ == "__main__":
    save()
