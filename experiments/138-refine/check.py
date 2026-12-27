"""Audit the field, winding and propagation comparisons in study 138."""
from collections import Counter, defaultdict
from csv import DictReader
from fractions import Fraction
from math import isfinite
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Checks require Python assertions.")


# Post-run diagnostic. The original solver flagged one candidate in trial 3.
# Read back its two distinct values from a separate in-memory replay. The
# independent stepper below checks all four corners without the solver.
AXIS = ("A", "R", 8, 16, 0)
TICK, BOND = 685, 927
LEFT = complex(.01831171890615644, -.00436495070563768)
RIGHT = complex(-.001956916367961657, .008510682090233933)
DIAGNOSTIC = LEFT, RIGHT, RIGHT, LEFT


def csv_rows(path):
    with path.open() as f:
        yield from DictReader(f)


def jobs():
    core = {("L", q, 5*q, a) for q in (8, 16, 32, 64) for a in (0, 1)}
    core.update(("R", q, 2*q, 0) for q in (8, 16, 32, 64))
    core.update(("L", 8, 40, a/4) for a in (1, 2, 3))
    core.update(("L", 16, 40, a) for a in (-2, -1, 0))
    return {(mask, *x) for mask in "AP" for x in core} | {
        ("J", "R", 32, 64, 0), ("J", "R", 64, 128, 0)}


def corners(event):
    return tuple(complex(float(event[s+"1"]), float(event[s+"2"])) for s in "pwzs")


def orient(z, w):
    return (z.conjugate()*w).imag


def classify(cell, depth=0):
    """Use the oriented boundary and Jacobian, subdividing ambiguous cells."""
    p, w, z, s = cell
    for axis in (complex.real, complex.imag):
        values = [axis.__get__(c) for c in cell]
        if min(values) > 0 or max(values) < 0:
            return []
    # The bilinear Jacobian is affine and the boundary is a polygon.
    pairs = list(zip(cell, (w, z, s, p)))
    signs = [orient(a, b) for a, b in pairs]
    signs.extend(orient(a, b) for a in (w-p, z-s) for b in (s-p, z-w))
    if min(signs) > 0:
        return [1]
    if max(signs) < 0:
        return [-1]
    assert depth < 20, ("undecided candidate", cell)
    edges = [(a+b)/2 for a, b in pairs]
    middle = sum(cell)/4
    found = []
    for k, corner in enumerate(cell):
        found.extend(classify((corner, edges[k], middle, edges[k-1]), depth+1))
    return found


def verify_cell(e, q, r):
    tick, j, sign = int(e["tick"]), int(e["bond"]), int(e["sign"])
    t = r*float(e["time"])-tick+1
    x = q*float(e["position"])-j-.5
    assert 42*r < tick <= 120*r and 0 <= j < 216*q and 0 < t < 1 and 0 < x < 1
    p, w, z, s = corners(e)
    value = (1-x)*((1-t)*p+t*w)+x*((1-t)*s+t*z)
    assert abs(value) < 1e-10
    sign_of_zero = orient((1-x)*(w-p)+x*(z-s), (1-t)*(s-p)+t*(z-w))
    assert sign_of_zero*sign > 0


def warning():
    # The two spatial edges are points. Test the entire line containing
    # the remaining chord, in exact arithmetic on the recorded floats.
    p, w, z, s = DIAGNOSTIC
    assert p == s and w == z and not classify(DIAGNOSTIC)
    a, b, c, d = map(Fraction, (p.real, p.imag, w.real, w.imag))
    assert (a*d-b*c)**2 > Fraction(6, 1000)**2*((a-c)**2+(b-d)**2)


def load():
    ids, summary = {}, {}
    for rec in csv_rows(HERE/"trials.csv"):
        k = int(rec["id"])
        name = (rec["mask"], rec["method"], int(rec["q"]), int(rec["r"]), float(rec["alpha"]))
        assert k not in ids and name not in summary
        ids[k], summary[name] = name, rec
        assert int(rec["unresolved"]) == int(name == AXIS)
        for attr in ("energy", "min_vertex"):
            assert 0 < float(rec[attr]) < float("inf")
    assert set(summary) == jobs() and set(ids) == set(range(1, 39))
    warning()
    local, events = defaultdict(dict), defaultdict(list)
    for rec in csv_rows(HERE/"local.csv"):
        z = complex(float(rec["real"]), float(rec["imag"]))
        point = (float(rec["time"]), float(rec["position"]))
        probes = local[ids[int(rec["id"])]]
        assert point not in probes and isfinite(abs(z))
        probes[point] = z
    for e in csv_rows(HERE/"events.csv"):
        name = ids[int(e["id"])]
        verify_cell(e, *name[2:4])
        events[name].append(e)
    grid = {(t/4, x/2) for t in range(168, 189) for x in range(84, 93)}
    for name, rec in summary.items():
        assert set(local[name]) == grid and len(events[name]) == int(rec["events"])
        assert int(rec["w42"]) + sum(int(e["sign"]) for e in events[name]) == int(rec["w120"])
        cells = defaultdict(list)
        for e in events[name]:
            cells[e["tick"], e["bond"]].append(e)
        for group in cells.values():
            assert len({corners(e) for e in group}) == 1
            assert sorted(int(e["sign"]) for e in group) == sorted(classify(corners(group[0])))
        times = [float(e["time"]) for e in events[name]]
        assert times == sorted(times)
    return summary, local, events


def replication(events):
    source = HERE.parent/"133-mesh"/"contacts.csv"
    if not source.is_file():
        source = HERE/"contacts133.csv"
    old = defaultdict(list)
    for rec in csv_rows(source):
        old[rec["case"]].append(rec)
    comparison = []
    for name in "AP":
        for base, q, r in (("C2", 8, 40), ("F", 16, 40), ("F2", 16, 80)):
            if name == "P" and base == "F2":
                continue
            key = name+"-"+base
            assert old[key]
            case = events[name, "L", q, r, 0]
            for new, e in zip(case, old[key], strict=True):
                def center(field):
                    return (int(e[field+"_lo"])+int(e[field+"_hi"]))/2**37
                time = (int(e["tick"])-1+center("time"))/r
                x = ((int(e["site"])+.5+center("space"))/q-(136 if name == "A" else 0)) % 216
                assert int(new["sign"]) == int(e["positive"])-int(e["negative"])
                comparison.extend((abs(float(new["time"])-time), abs(float(new["position"])-x)))
    assert max(comparison) < 1e-7
    return max(comparison)


def report(summary, local, events, details):
    scores = defaultdict(Counter)

    def score(label, passed):
        scores[label][bool(passed)] += 1

    def disagreement(name, other):
        return max(abs(v-local[other][k]) for k, v in local[name].items())

    def signs(name):
        return [int(row["sign"]) for row in events[name]]

    anchor = replication(events)
    if details:
        print("maximum discrepancy with 133", anchor)
    for mask in "AP":
        fine = []
        for method, rate, alpha in (("L", 5, 0), ("L", 5, 1), ("R", 2, 0)):
            group = [(mask, method, q, q*rate, alpha) for q in (8, 16, 32, 64)]
            fine.append(group[-1])
            for job in group:
                if job[1:] == ("L", 8, 40, 0):
                    continue
                score("predicted history and winding", signs(job) == [-1] and int(summary[job]["w120"]) == -1)
                score("predicted low energy", float(summary[job]["energy"]) < .88)
            deltas = [disagreement(a, b) for a, b in zip(group, group[1:])]
            score("decreasing probe errors", deltas[-1] < deltas[-2])
            if details:
                print("refine", mask, method, alpha, deltas)
        for field in ("time", "position"):
            observed = [float(e[field]) for job in fine for e in events[job] if e["sign"] == "-1"]
            span = max(observed)-min(observed) if len(observed) == 3 else float("inf")
            score("fine spans", span < .03)
            if details:
                print("fine", mask, field, observed, "span", span)
        baseline = disagreement((mask, "L", 8, 40, 0), (mask, "L", 16, 40, 0))
        if details:
            print("unmatched baseline", mask, baseline)
        for i in (1, 2, 3):
            a = mask, "L", 8, 40, i/4
            options = [(mask, "L", 16, 40, j) for j in (-2, -1, 0)]
            candidate = options[i-1]
            errors = [disagreement(a, b) for b in options]
            score("same signed sequence", signs(a) == signs(candidate))
            score("smaller than baseline", errors[i-1] < baseline)
            score("strictly closest matching error", errors[i-1] < min(errors[:i-1]+errors[i:]))
            if i != 2:
                for b in (a, candidate):
                    score("gain prediction", (1 in signs(b)) == (i == 1))
            if details:
                print("match", mask, i/4, signs(a), signs(candidate), errors)
    for m, method, q, r, a in sorted(summary):
        if m != "P":
            continue
        key = method, q, r, a
        delta = disagreement(("P", *key), ("A", *key))
        extra = None
        if ("J", *key) in summary:
            extra = disagreement(("P", *key), ("J", *key))
            score("outside cone", delta < 1e-8)
            score("inside cone", extra > .001)
        if details:
            print("transfer", key, delta, extra)
    if details:
        for test, counts in scores.items():
            print(test, counts[True], "/", counts.total())
    return scores


def replay(job, rec, probes, zeros):
    """Recompute both trajectories with a different arrangement of all stencils."""
    import numpy as np
    name, method, q, r, alpha = job
    mask = {"A": [0, 7, 10, 12, 16, 18], "P": [0, 7, 10], "J": [0, 7, 10, 11]}[name]
    half = (np.arange(4*q)+.5)/(4*q)
    poly = 10*half**3-15*half**4+6*half**5
    pulse = np.zeros((27, 8*q))
    pulse[mask] = np.r_[poly, poly[::-1]]
    v = 2.235j*(pulse.ravel()-1/9)*np.sqrt(6237/466)
    u = np.ones_like(v)
    gamma = 61/1000
    if method == "L":
        prior = u-v/r*(1+gamma/(2*r))

        def step(w, old):
            c = np.roll(w, -1)-w
            lap = c-np.roll(c, 1)
            if alpha:
                lap -= (alpha/12)*(np.roll(lap, -1)+np.roll(lap, 1)-2*lap)
            force = lap*q**2 + (1-abs(w)**2)*w
            return w+((1-gamma/(2*r))*(w-old)+force/r**2)/(1+gamma/(2*r))
    else:
        def rhs(w, speed):
            lap = np.zeros_like(w)
            for j, c in enumerate((1.5, -.15, 1/90), 1):
                lap += c*((np.roll(w, j)-w)+(np.roll(w, -j)-w))
            return speed, lap*q*q + w*(1-(w*w.conj()).real) - gamma*speed

        def rk4(w, speed):
            k, l = rhs(w, speed)
            x, y = k, l
            for step_size, weight in ((.5, 2), (.5, 2), (1., 1)):
                k, l = rhs(w+k*(step_size/r), speed+l*(step_size/r))
                x, y = x+k*weight, y+l*weight
            return w+x/(6*r), speed+y/(6*r)

    def winding(w):
        nxt = np.roll(w, -1)
        positive = w.imag > 0
        return int(np.sum((np.roll(positive, -1).astype(int)-positive)*((w.conj()*nxt).imag*
                       (nxt.imag-w.imag) > 0)))

    def candidates(a, b):
        # Keep a bond if its possible real and imaginary intervals contain zero.
        valid = None
        for left, right in ((a.real, b.real), (a.imag, b.imag)):
            lo, hi = np.minimum(left, right), np.maximum(left, right)
            crossed = (np.minimum(lo, np.roll(lo, -1)) <= 0) & (np.maximum(hi, np.roll(hi, -1)) >= 0)
            valid = crossed if valid is None else crossed & valid
        return np.flatnonzero(valid)

    expected = defaultdict(list)
    for e in zeros:
        expected[int(e["tick"]), int(e["bond"])].append(e)
    old = None
    axis_checked = False
    delta = 0.
    for t in range(120*r+1):
        if t >= 42*r:
            if t == 42*r:
                assert winding(u) == int(rec["w42"])
            else:
                for j in candidates(old, u):
                    k = (j+1) % len(u)
                    cell = tuple(map(complex, (old[j], u[j], u[k], old[k])))
                    group = expected.pop((t, j), [])
                    assert sorted(classify(cell)) == sorted(int(e["sign"]) for e in group)
                    if job == AXIS and (t, j) == (TICK, BOND):
                        assert not group
                        delta = max(delta, max(abs(z-w) for z, w in zip(DIAGNOSTIC, cell)))
                        assert all(z.real+2*z.imag > .009 for z in cell)
                        axis_checked = True
                    for e in group:
                        delta = max(delta, max(abs(z-w) for z, w in zip(corners(e), cell)))
            if t <= 47*r and 4*t % r == 0:
                for x in range(84, 93):
                    j = x*q//2
                    center = sum(c*u[j+i] for i, c in zip(range(-2, 2), (-1, 9, 9, -1)))/16
                    delta = max(delta, abs(center-probes[t/r, x/2]))
            old = u
        if t == 120*r:
            break
        if method == "L":
            prior, u = u, step(u, prior)
        else:
            u, v = rk4(u, v)
    assert not expected and winding(u) == int(rec["w120"])
    assert axis_checked == (job == AXIS)
    if method == "L":
        v = .5*r*(step(u, prior)-prior)
    gradient = q*np.diff(u, prepend=u[-1])
    energy = (np.vdot(v, v).real/2+np.vdot(gradient, gradient).real/2+np.sum((1-abs(u)**2)**2)/4)/q
    delta = max(delta, abs(energy-float(rec["energy"])), abs(abs(u).min()-float(rec["min_vertex"])))
    assert delta < 2e-6, (job, delta)
    return delta


if __name__ == "__main__":
    summary, local, events = load()
    report(summary, local, events, "--details" in sys.argv)
    checked = "--replay" in sys.argv
    if checked:
        for job in summary:
            discrepancy = replay(job, summary[job], local[job], events[job])
            print("138 independent replay", job, discrepancy, flush=True)
    print("138 checked", len(summary), "launches and", sum(map(len, local.values())),
          "probes", "with replay" if checked else "conditional on recorded trajectories")
