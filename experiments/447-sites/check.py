"""447. Independent audit with determinants and ordered cell capacities."""
import argparse
import csv
import importlib.util
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path


HERE = Path(__file__).resolve().parent
helper = HERE/"check444.py"
if not helper.is_file():
    helper = HERE.parent/"444-sines"/"check.py"
spec = importlib.util.spec_from_file_location("check444", helper)
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
PL, PH, A, D = old.PL, old.PH, old.A, old.D
need = old.need
TICKS = (0, 1, 2, 4, 20, 40, 80, 100, 120, 140, 160, 200, 400,
         *range(600, 2001, 100), 2500)
SHORT = Q(49728918, 10**10)


def sine_error(multiplier):
    # x = multiplier*pi. Enclose both s=sin x and c=cos x.
    # Compute s(1.650-.890c+.084(3-4s^2)) by intervals.
    if multiplier == Q(1, 2):
        return PL/2-Q(1566, 1000), PH/2-Q(1566, 1000)
    c, s = old.circle(PL*multiplier)
    need(s > 1 and c < -1)
    bounds = []
    for x, y in ((s-1, c-1), (s+1, c+1)):
        bounds.append(1902*D*D-890*y*D-336*x*x)
    assert min(bounds) > 0 and max(bounds) == bounds[0]
    return (PL*multiplier-Q((s+1)*bounds[0], 1000*D**3),
            PH*multiplier-Q((s-1)*bounds[1], 1000*D**3))


def exchange(lo, hi, encoding):
    end = old.rounded(lo*D)
    need(end == old.rounded(hi*D))
    points = [end]+[old.rounded(Q(end*old.circle(i*PL/7)[0], D)) for i in (1, 2, 3)]
    for stage in range(7):
        matrix = [[old.circle(Q(l*x, D))[1] for l in (1, 2, 3)]+[D*(-1)**j]
                  for j, x in enumerate(points)]
        try:
            solution = old.cramer(matrix, points)
        except ZeroDivisionError:
            raise old.Unknown() from None
        proposed = [old.rounded(z*D) for z in solution[:3]]
        if stage == 6:
            encoding[:] = proposed
        scaled = [1000*z for z in proposed]
        points = old.sign_grid(scaled, end)
    old.bracket(scaled, points, lo)
    return points


def adjusted(multiplier, coeff):
    points = exchange(PL*multiplier, PH*multiplier, coeff)
    # Residual in units of 1/D^2. The endpoint is the true arc end.
    error = sum(map(abs, coeff))
    if multiplier == Q(1, 2):
        val = (coeff[0]-coeff[-1])*D
        guard = 0
    else:
        val = sum(x*old.circle(l*multiplier*PL)[1] for l, x in enumerate(coeff, 1))
        guard = error
    boxes = [(PL*multiplier*D**2-val-guard, PH*multiplier*D**2-val+guard)]
    interior = error+old.X*(D+sum(i*abs(z) for i, z in enumerate(coeff, 1)))
    for x in points[1:]:
        diff = x*D-sum(h*old.circle(Q(i*x, D))[1] for i, h in enumerate(coeff, 1))
        boxes.append((diff-interior, diff+interior))
    lower = max(max(a, -b, 0) for a, b in boxes)
    upper = max(max(b, -a) for a, b in boxes)
    if multiplier == Q(1, 2):
        need(lower*10**10//D**2 == upper*10**10//D**2 == 38650459)
        need(error*10**10//D == 21893809722)
    return Q(lower, D**2), Q(upper, D**2)


def verify_tick(t):
    x = Q(5000+t, 10000)
    b = Q(10000+t, 20000)
    assert Q(1, 2) <= b <= x <= Q(3, 4)
    factor = Q(2792*t, 10**7)
    boxes = [(SHORT+factor*PL, SHORT+factor*PH)]
    for mu in (x, b):
        try:
            sides = sine_error(mu)
            if len(boxes) == 1:
                boxes.append(tuple(SHORT+max(0, y-SHORT)/(4*b) for y in sides))
            else:
                boxes.append(tuple(max(SHORT, y) for y in sides))
        except old.Unknown:
            boxes.append(None)
    coeff = []
    try:
        boxes.append(adjusted(b, coeff))
    except old.Unknown:
        boxes.append(None)
    for e4 in range(2):
        result = []
        for column, box in enumerate(boxes):
            value = 0
            if box is not None:
                weight = Q(2179, 1000) if column < 3 else Q(sum(map(abs, coeff)), D)
                bounds = ((4*pi-1600*r-e4*weight)*625000000
                          for pi, r in zip((PL, PH), reversed(box)))
                a, z = (y//1 for y in bounds)
                if a == z:
                    value = a
            result.append(value)
        yield tuple([t, e4]+result+(coeff or [0]*3))


def contracts(h, w, masses, goal):
    top = Q(max(w)+old.Y, D)
    need(not PL*h <= top <= PH*h)
    if top >= PH*h or min(w) <= old.Y:
        return False
    matrix, residual = old.mirror_system(w, masses, goal)
    c = old.inverse_bound(matrix)
    s = sum(map(abs, masses))
    return (2*c*(max(map(abs, residual))+s+1) < old.Y and
            2*c*s*3*(1+3*old.Y) < D)


def ordered(t, h, m, w, goal):
    # Express upper angles and capacities as multiples of pi.
    # Sentinels on both sides check strict comparisons.
    active = sum(map(abs, m))
    filler = (195-h*active)/(400-active)
    span = Q(t, 10000)
    assert filler > 0 and goal[0] == old.PD
    assert goal[1] == -goal[2] == goal[3]
    assert all(Q(abs(2*x), 800*D) == Q(goal[1], 400*D) for x in goal[1:])
    saved = []
    limits = []
    room = True
    for n in (97, 98):
        cap = Q(n+100, 200)
        direction = 2*n-195
        assert filler*(400-active)+h*active+direction == 2*n
        values = [(filler, filler)]*(400-active)
        for mass, center in zip(m, w):
            dx = center*direction*(1 if mass > 0 else -1)
            if h+Q(dx-old.Y, D)/PL <= 0:
                need(h+Q(dx-old.Y, D)/PH <= 0)
                room = False
            top = Q(dx+old.Y, D)
            ends = sorted((h+top/PL, h+top/PH))
            values.extend([tuple(ends)]*abs(mass))
        left, right = [sorted(side) for side in zip(*values)]
        assert len(left) == len(right) == 400
        for size in (1-span, 1, 1+span):
            need(sum(v < cap*size for v in left) == sum(v < cap*size for v in right))
        hi = sum(x >= cap for x in right)
        lo = sum(x < cap*(1-span) for x in right)
        saved.extend((hi, lo))
        limits.append((right, cap))
        room = room and right[-1] < cap*(1+span)
    k = max(saved[0], saved[2])
    enough = room and k <= min(200, saved[1], saved[3])
    if k <= 200:
        lengths = [1-span]*k+[1]*(400-2*k)+[1+span]*k
        assert sum(lengths) == 400 and min(lengths) > 0
        fits = all(v < step*cap for seq, cap in limits for v, step in zip(seq, lengths))
        assert enough == (room and fits)
    return saved, int(enough)


@lru_cache(maxsize=None)
def start(h):
    lo, hi = PL*h-Q(1, 200), PH*h-Q(1, 200)
    assert 0 < lo < hi < PL*h and 400*h > 195
    return exchange(lo, hi, [])


def replay(t, e4):
    goal = [old.PD, D*e4//4, -D*e4//4, D*e4//4]
    h = Q(197*(10000+t), 4000000)
    w, m = [], []
    counts = [-1]*4
    code = 0
    try:
        w = start(h)
        entries = [w]+[[old.circle(Q(l*x, D))[1] for x in w] for l in (1, 2, 3)]
        try:
            m = [old.rounded(k) for k in old.cramer(entries, goal)]
        except ZeroDivisionError:
            raise old.Unknown() from None
        s = sum(map(abs, m))
        if 0 not in m and s < 400 and 195 > h*s:
            steps = 0
            try:
                while max(map(abs, w)) <= 2*D and steps < 8:
                    matrix, rhs = old.mirror_system(w, m, goal)
                    delta = old.cramer(matrix, rhs)
                    w = [old.rounded(x-y*D) for x, y in zip(w, delta)]
                    steps += 1
                if steps == 8 and max(map(abs, w)) <= 2*D and contracts(h, w, m, goal):
                    counts, code = ordered(t, h, m, w, goal)
            except ZeroDivisionError:
                code = 0
    except old.Unknown:
        code = -1
    return tuple([t, e4]+(m or [0]*4)+[sum(map(abs, m))]+(w or [0]*4)+counts+[code])


def read(name, keys, count):
    with (HERE/name).open(newline="") as stream:
        first, *rows = csv.reader(stream)
    assert first == keys.split() and len(rows) == count
    result = []
    for row in rows:
        value = tuple(map(int, row))
        assert len(row) == len(first) and list(map(str, value)) == row
        result.append(value)
    return iter(result)


def audit(details):
    misses, pending, hits = [], [], 0

    def check(key, ok, resolved=True):
        nonlocal hits
        if not resolved:
            pending.append(key)
        elif not ok:
            misses.append(key)
        else:
            hits += 1

    assert old.labels(10) == 97
    assert sum(map(abs, old.SHORT)) == 2179*D
    assert sum(i*abs(v) for i, v in enumerate(old.SHORT, 1)) == 2792*D
    assert sine_error(Q(1, 2))[0] > 0
    for u in (-1, -2, -3, -4):
        cubic = 110-894*u+1780*u**2-1008*u**3
        assert old.sign_polynomial(old.SHORT, u*D) == cubic*D**4 > 0

    upper = read("spacing.csv", "t e4 direct sum shift weights A1 A2 A3", 58)
    lower = read("limits.csv", "t e4 m0 m1 m2 m3 S w0 w1 w2 w3 high97 low97 high98 low98 code", 34)
    found, lost = {}, {}
    for t in TICKS:
        exact, noisy = verify_tick(t)
        assert exact[-3:] == noisy[-3:]
        for e4, fresh in enumerate((exact, noisy)):
            key = t, e4
            actual = next(upper)
            ok = fresh == actual and 0 not in fresh[2:6]
            check(("spacing", key), ok, ok)
            found[key] = [v if v == u else 0 for v, u in zip(fresh[2:6], actual[2:6])]
            if details:
                print(*actual)

    for t in TICKS:
        if 0 < t < 600:
            continue
        for e4 in (0, 1):
            actual = next(lower)
            key = t, e4
            expected = replay(t, e4)
            ok = actual == expected and expected[-1] != -1
            check(("limits", key), ok, ok)
            lost[key] = expected[-1] if ok else -1
            if details:
                print(*actual)
    assert len(found) == 58 and len(lost) == 34

    for e in (0, 1):
        targets = [(2, 2), (140, 140), (160, 160), (800, 1200)]
        if e:
            targets = [(1, 1), (80, 80), (80, 80), (600, 900)]
        best = []
        valid = True
        for i, (low, high) in enumerate(targets):
            values = [found[t, e][i] for t in TICKS]
            flags = [v > 0 for v in values]
            resolved = all(values)
            valid = valid and resolved
            check(("initial", e, i), flags[0] and not flags[-1] and
                  flags == sorted(flags, reverse=True), resolved)
            last = max((t for t, good in zip(TICKS, flags) if good), default=-1)
            check(("last", e, i), low <= last <= high, resolved)
            best.append(last)
        check(("improvement", e), best[-1] > max(best[:-1]), valid)
        attempted = [(t, value) for (t, k), value in sorted(lost.items()) if k == e]
        status = [v for _, v in attempted]
        check(("terminal", e), status == sorted(status) and min(status) == 0
              and max(status) == 1, min(status) >= 0)
        low, high = (800, 1300) if e else (1100, 1600)
        first = next((t for t, v in attempted if v == 1), None)
        check(("first", e), first is not None and low <= first <= high, min(status) >= 0)

        safe = {u for (t, k), row in found.items() if k >= e and max(row) > 0
                for u in TICKS if u <= t}
        fails = {u for (t, k), value in lost.items() if k <= e and value == 1
                 for u in TICKS if u >= t}
        assert safe.isdisjoint(fails)
        yes = max(safe, default=-1)
        no = min(fails, default=None)
        whole = all(0 not in v for (_, k), v in found.items() if k >= e)
        whole = whole and all(v >= 0 for (_, k), v in lost.items() if k <= e)
        check(("width", e), bool(safe and fails) and no-yes <= 600, whole)
        check(("open", e), bool(safe and fails and set(TICKS)-safe-fails), whole)
        print("4e", e, "last", best, "first collision", first,
              "with transfers", yes, no)
    print("447 checked 58 rows of margins and 34 mirror proposals.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(pending), pending)
    if pending:
        raise SystemExit("Resolve controls before using dependent conclusions")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
