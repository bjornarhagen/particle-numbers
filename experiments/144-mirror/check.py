"""Check time, location and reflection at the folded zero of study 144."""
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
import csv
from math import sqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Checks require assertions.")


def records(name):
    with (HERE/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def expected():
    jobs = {("B", q, .5, 5*q) for q in (52, 54, 55, 56, 57, 58, 60, 64, 72, 80)}
    jobs.update(("B", q, 0., 5*q) for q in range(55, 59))
    jobs.update(("B", q, .5, 5*q//2) for q in (54, 56, 58))
    jobs.update(("A", q, .5, 5*q) for q in (56, 57, 64))
    jobs.update(("C", q, .5, 5*q) for q in (57, 64))
    jobs.update(("B", q, shift, 5*q) for shift in (.25, .75) for q in (57, 64))
    return jobs


def axis(job):
    name, q, shift, r = job
    return name == "B" and 55 <= q <= 58 and shift in (0, .5) and r == 5*q


def corners(row):
    return tuple(complex(float(row[label+"1"]), float(row[label+"2"])) for label in "pwzs")


def solve(points, job, tick, j):
    """Eliminate time instead of space. Use decimal polynomials on archived corner values."""
    _, q, shift, r = job
    with localcontext() as ctx:
        ctx.prec = 75
        real, imag = (tuple(Decimal(z) for z in parts) for parts in
                      ([p.real for p in points], [p.imag for p in points]))

        def coefficients(values):
            p, w, z, s = values
            return p, s-p, w-p, p-s+z-w
        a, b, c, d = coefficients(real)
        A, B, C, D = coefficients(imag)
        u, v, w = b*D-B*d, a*D+b*C-A*d-B*c, a*C-A*c
        if not u:
            if not v:
                assert w, "degenerate cell"
                return []
            candidates = [-w/v]
        else:
            disc = v*v-4*u*w
            if disc < 0:
                return []
            candidates = [(-v+sign*disc.sqrt())/(2*u) for sign in (-1, 1)]
        result = []
        for x in candidates:
            if j is not None and not 0 <= x <= 1:
                continue
            s = Decimal(shift)
            if j is None:
                position = (s*s+x*(2*s+1))/(q*q)
                if abs(position) > Decimal(".02"):
                    continue
            else:
                position = (s+j+x)/q
                if abs(position) > 1:
                    continue
            xt, yt = c+d*x, C+D*x
            if xt == yt == 0:
                assert a+b*x or A+B*x
                continue
            t = -(a+b*x)/xt if abs(xt) >= abs(yt) else -(A+B*x)/yt
            if not 0 <= t <= 1:
                continue
            time = (t+tick-1)/r
            if j is None and not Decimal("42.75") <= time <= Decimal("42.9"):
                continue
            assert abs(a+b*x+t*xt) < Decimal("1e-24")
            assert abs(A+B*x+t*yt) < Decimal("1e-24")
            xd, yd = b+d*t, B+D*t
            det = xt*yd-yt*xd
            assert det
            sine = abs(det)/((xd*xd+yd*yd)*(xt*xt+yt*yt)).sqrt()
            result.append((float(time), float(position), 1 if det > 0 else -1, float(sine)))
        return sorted(result)


def saved(row, field):
    return float(row["time"]), float(row[field]), int(row["sign"]), float(row["sine"])


def compare(a, b, tol):
    assert len(a) == len(b), (a, b)
    for p, q in zip(sorted(a), sorted(b)):
        assert p[2] == q[2] and max(abs(x-y) for x, y in zip(p, q)) < tol, (p, q)


def load():
    ids, summary = {}, {}
    for row in records("trials"):
        k = int(row["id"])
        name = row["mask"], int(row["q"]), float(row["shift"]), int(row["rate"])
        assert k not in ids and name not in summary
        assert not int(row["unresolved"]), (k, row["unresolved"])
        ids[k] = name
        summary[name] = int(row["events"]), int(row["fitted"])
    assert set(summary) == expected() and set(ids) == set(range(1, 27))
    by_cell = defaultdict(lambda: defaultdict(list))
    for table in ("events", "probes"):
        for row in records(table):
            job = ids[int(row["id"])]
            j = int(row["bond"]) if table == "events" else None
            if table == "probes":
                assert axis(job) and not int(row["unresolved"])
            tick = int(row["tick"])
            assert 42*job[-1] < tick <= 43*job[-1]
            by_cell[job][tick, j].append(row)
    events, fits = {}, {}
    for job, sizes in summary.items():
        _, q, shift, r = job
        cells = by_cell[job]
        data, fit = [], []
        expected_ticks = {t for t in range(42*r, 43*r+1)
                          if 4*t >= 171*r and 10*(t-1) <= 429*r} if axis(job) else set()
        assert {t for t, j in cells if j is None} == expected_ticks
        for (tick, j), rows in cells.items():
            assert len({corners(row) for row in rows}) == 1
            reading = [saved(row, "y" if j is None else "offset") for row in rows if row["time"]]
            if j is not None:
                assert len(rows) == len(reading) and -q-1 <= j <= q
                for when, where, _, _ in reading:
                    assert 42 < when < 43 and abs(where) < 1
            else:
                assert len(rows) == max(len(reading), 1)
            comparison = solve(corners(rows[0]), job, tick, j)
            compare(reading, comparison, 1e-8)
            (fit if j is None else data).extend(reading)
        assert (len(data), len(fit)) == sizes
        events[job] = sorted(data, key=lambda event: event[1])
        fits[job] = fit
    return events, fits, by_cell


def predict(q, r):
    z0, t0 = .0993555335363, 42.7102297591128
    z1, t1 = .0226521857441, 42.7931140096811
    z2, t2 = .10199497, 42.7079922602509
    v = (64/q)**2
    p = (5*q/r)**2-1
    return (z0+v*(z1-z0+p*(z2-z0)), t0+v*(t1-t0+p*(t2-t0)),
            sqrt(z0)+v*(sqrt(z1)-sqrt(z0)))


def score(events, fits, details):
    tests = defaultdict(Counter)
    for job, zeros in events.items():
        mask, q, shift, r = job
        y, when, x = predict(q, r)
        signs = [z[2] for z in zeros]
        if mask == "B" and shift in (0., .5):
            group = "base" if r == 5*q else "secondary"
            if q == 64:
                group = "replication"
            tests[group+" onset"][signs == ([-1, 1] if y > 0 else [])] += 1
            if r == 5*q:
                tests[group+" X onset"][signs == ([-1, 1] if x > 0 else [])] += 1
            if len(zeros) == 2:
                dl = abs(zeros[0][0]-zeros[1][0])
                dr = abs(zeros[0][1]+zeros[1][1])
                tests[group+" symmetry"][max(dl, dr) < 1e-8] += 1
                tests[group+" timing"][max(abs(t-when) for t, *_ in zeros) < .02] += 1
                tests[group+" offset"][max(abs(pos**2-y) for _, pos, *_ in zeros) < .004] += 1
            if axis(job):
                vals = fits[job]
                ok = len(vals) == 1 and vals[0][1]*y > 0
                tests["virtual sign"][ok] += 1
                tests["virtual error"][len(vals) == 1 and abs(vals[0][1]-y) < .002] += 1
                tests["virtual sine"][len(vals) == 1 and vals[0][3] > .05] += 1
            if details:
                print("prediction", job, y, when, x, "read", zeros, "axis", fits[job])
        elif mask == "A":
            other = events["B", q, shift, r]
            tests["same despite reach"][len(other) == len(zeros) and
                all(z[2] == v[2] and max(abs(z[i]-v[i]) for i in (0, 1)) < 1e-8
                    for z, v in zip(zeros, other))] += 1
        elif mask == "C":
            tests["deletion"][not zeros] += 1
        else:
            diff = abs(zeros[0][0]-zeros[1][0]) if len(zeros) == 2 else 0
            tests["split"][1e-9 < diff < 1/r] += 1
            if shift == .25:
                other = events["B", q, .75, r][::-1]
                tests["reflected"][len(zeros) == len(other) == 2 and all(
                    z[2] == -v[2] and max(abs(z[0]-v[0]), abs(z[1]+v[1])) < 1e-8
                    for z, v in zip(zeros, other))] += 1
            if details:
                print("shift", job, diff)
    if details:
        for name, tally in tests.items():
            print(name, tally[True], "/", tally.total())


def replay(job, data):
    import numpy as np
    name, q, shift, r = job
    indexes = {"A": (0, 7, 10, 12, 16, 18), "B": (10, 12, 16, 18), "C": (12, 16, 18)}[name]
    n, start = (216, 0) if name == "A" else (96, 68)
    pulse = np.zeros(n*q)
    s = 1-abs((np.arange(8*q)+shift)/(4*q)-1)
    for slot in indexes:
        x = (8*slot-start)*q
        pulse[x:x+8*q] = s**3*(10+s*(6*s-15))
    u = np.ones(n*q, complex)
    a = 61/(2000*r)
    v = 1j*(1-a)*(447/200)*np.sqrt(6237/466)*(pulse-1/9)
    idx = (116-start)*q
    low = idx-q-1
    high = idx+q+2
    remaining = set(data)
    worst = 0.
    found = []
    for t in range(1, 43*r+1):
        old, u = u, u+v/r
        increment = np.roll(u, -1)-u
        force = q*q*(increment-np.roll(increment, 1))+u*(1-abs(u)**2)
        v = ((1-a)*v+force/r)/(1+a)
        if t <= 42*r:
            continue
        prev, now = old[low:high], u[low:high]
        keep = np.ones(len(now)-1, dtype=bool)
        for a0, b0 in ((prev.real, now.real), (prev.imag, now.imag)):
            pos = (a0 > 0) & (b0 > 0)
            neg = (a0 < 0) & (b0 < 0)
            keep &= ~(pos[:-1] & pos[1:] | neg[:-1] & neg[1:])
        tests = [(int(k-q-1), int(k)) for k in np.flatnonzero(keep)]
        if (t, None) in remaining:
            tests.append((None, q+1))
        for j, k in tests:
            cell = tuple(map(complex, (prev[k], now[k], now[k+1], prev[k+1])))
            solutions = solve(cell, job, t, j)
            if j is not None:
                found.extend(solutions)
            held = data.get((t, j), [])
            if held:
                remaining.remove((t, j))
                worst = max(worst, max(abs(x-y) for x, y in zip(cell, corners(held[0]))))
            recorded = [saved(z, "y" if j is None else "offset") for z in held if z["time"]]
            compare(recorded, solutions, 2e-6)
    assert not remaining and worst < 2e-7, (job, remaining, worst)
    if shift in (.25, .75):
        # Post-run diagnostic. A generic solution tolerance can exceed
        # this small difference, so report its actual replay value.
        separate = abs(found[0][0]-found[1][0]) if len(found) == 2 else 0.
        print("144 replay shifted difference", q, shift, separate,
              "within forecast", 1e-9 < separate < 1/r, flush=True)
    return worst


if __name__ == "__main__":
    events, fits, cells = load()
    score(events, fits, "--details" in sys.argv)
    full = "--replay" in sys.argv
    if full:
        for job in events:
            print("144 replay", job, replay(job, cells[job]), flush=True)
    print("144 verified", len(events), "windows and", sum(map(len, events.values())),
          "events", "with independent replay" if full else "conditional on recorded trajectories")
