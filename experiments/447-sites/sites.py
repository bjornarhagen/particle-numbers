"""447. Test three step averages with bounded movement of the sites."""
import csv
import sys
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path


HERE = Path(__file__).resolve().parent
if not (HERE/"sines.py").is_file():
    sys.path.insert(0, str(HERE.parent/"444-sines"))
import sines as base


P, Q = base.P, base.Q
J = 400
TICKS = (0, 1, 2, 4, 20, 40, 80, 100, 120, 140, 160, 200, 400,
         *range(600, 2001, 100), 2500)
H0 = F(195, J)
W0 = F(2179, 1000)
E0 = F(49728918, 10**10)
R = F(1, 2**40)


def require(ok, message):
    base.require(ok, message)


def angle_error(x, weights, radius=F(0)):
    # Here x may be a multiple of pi represented with the lower
    # bound P. Allow Q both for that and for each rounded sine.
    if x == P/2:
        value = x-weights[0]+weights[2]
    else:
        value = x-sum(w*base.trig(l*x) for l, w in enumerate(weights, 1))
    pad = Q*(1+sum(map(abs, weights)))
    pad += radius*(1+sum(l*abs(w) for l, w in enumerate(weights, 1)))
    return value-pad, value+pad


@lru_cache(maxsize=None)
def fitted(arc):
    require(base.snap(arc) == base.snap(arc+F(1, base.W)), "endpoint rounding")
    seq = base.proposal(3, arc)
    coeff = next(seq)
    return coeff, next(seq)


def fresh(arc, tick, w):
    require(base.snap(arc) == base.snap(arc+F(1, base.W)), "endpoint rounding")
    seq = base.proposal(3, arc)
    w.extend(next(seq))
    positions = next(seq)
    errors = [angle_error(arc, w)]
    errors.extend(angle_error(x, w, F(1, 2**56)) for x in positions[1:])
    low = max(max(0, lo, -hi) for lo, hi in errors)
    high = max(max(-lo, hi) for lo, hi in errors)
    if tick == 0:
        assert base.tick((low, high)) == 38650459
        assert sum(map(abs, w))*10**10//1 == 21893809722
    return low, high


def spacing(t, unresolved):
    b = F(t, 20000)
    B = P*(F(1, 2)+b)
    X = B+P*b
    assert P/2 <= B <= X <= 3*P/4
    charge = F(2792, 1000)*2*b
    intervals = [(E0+charge*P, E0+charge*(P+Q))]
    for x in (X, B):
        try:
            lo, hi = angle_error(x, base.SIMPLE)
            scale = (2+4*b) if len(intervals) == 1 else F(1)
            intervals.append(tuple(E0+max(F(0), y-E0)/scale for y in (lo, hi)))
        except base.Open as exc:
            unresolved.append((t, len(intervals), str(exc)))
            intervals.append(None)
    coeff = []
    try:
        intervals.append(fresh(B, t, coeff))
    except base.Open as exc:
        unresolved.append((t, "weights", str(exc)))
        intervals.append(None)
    stored = [base.units(w, base.Z) for w in coeff] or [0]*3
    for e4 in (0, 1):
        values = []
        for i, box in enumerate(intervals):
            v = 0
            if box:
                assert all(isinstance(x, F) for x in box)
                w = W0 if i < 3 else sum(map(abs, coeff))
                noise = e4*w/(4*J)
                low = (P/J-box[1]-noise)*10**12//1
                high = ((P+Q)/J-box[0]-noise)*10**12//1
                if low == high and low:
                    v = low
                else:
                    unresolved.append((t, e4, i, "margin floor"))
            values.append(v)
        yield t, e4, *values, *stored


def compare(c, y):
    # Sign of c*pi+y. Keep equal rational multiples exact.
    if not c:
        return int(y > 0)-int(y < 0)
    x = c*P+y
    require(abs(x) > abs(c)/base.W, "cell comparison")
    return 1 if x > 0 else -1


def contracts(h, w, m, target):
    total = sum(map(abs, m))
    if min(w) <= R or compare(h, -max(w)-R) <= 0:
        return False
    f, matrix = base.residual(w, m, target)
    inverse = base.assemble(matrix)
    c = max(sum(map(abs, row)) for row in inverse)
    return (2*c*(max(map(abs, f))+(total+1)*Q) < R and
            6*c*total*(Q+3*R) < 1)


def layout(b, h, z, w, m, target):
    # h and z in units of pi. All other offsets are in radians.
    total = sum(map(abs, m))
    assert target[0] == base.snap(P)
    assert z > 0 and h*total+z*(J-total) == J*H0
    for l, a in enumerate(target[1:], 1):
        assert a == (-1)**(l+1)*target[1]
        difference = 2*abs(a)/J
        assert difference/2 == target[1]/J
    both = []
    counts = []
    room = True
    for n, side in ((97, -1), (98, 1)):
        cap = F(2*(n+100), J)
        assert J*H0+side == 2*n
        high, low, plain = [], [], []
        steps = [(h, side*(1 if mass > 0 else -1)*x, R, abs(mass))
                 for mass, x in zip(m, w)]
        for c, y, radius, count in steps+[(z, F(0), F(0), J-total)]:
            upper = y+radius
            if (compare(c, y-radius) <= 0 or
                    compare(c-cap*(1+2*b), upper) >= 0):
                room = False
            if compare(c-cap, upper) >= 0:
                group = high
            elif compare(c-cap*(1-2*b), upper) < 0:
                group = low
            else:
                group = plain
            group.extend([(c, upper)]*count)
        assert len(high)+len(low)+len(plain) == J
        counts.extend((len(high), len(low)))
        both.append((cap, high, low, plain))

    k = max(counts[::2])
    if not room or 2*k > J or min(counts[1::2]) < k:
        return counts, 0

    offsets = [-b, b]*k+[-b]*(J+1-2*k)
    lengths = [1+y-x for x, y in zip(offsets, offsets[1:])]
    assert min(lengths) > 0 and offsets[-1] == offsets[0] and sum(lengths) == J
    for cap, high, low, plain in both:
        spare = plain+low[k:]
        extra = k-len(high)
        assigned = []
        for pair in zip(high+spare[:extra], low[:k]):
            assigned.extend(pair)
        assigned.extend(spare[extra:])
        assert len(assigned) == J
        for (c, upper), length in zip(assigned, lengths):
            require(compare(c-length*cap, upper) < 0, "placed step")
    return counts, 1


def mirror(t, e4, unresolved):
    b = F(t, 20000)
    h = F(197, J)*(1+2*b)
    arc = h*P-F(1, 200)
    assert 0 < arc < h*P and h > H0
    m, points = [], []
    counts, code = [-1]*4, 0
    try:
        _, points = fitted(arc)
        matrix = [points]+[[base.trig(l*x) for x in points] for l in (1, 2, 3)]
        target = base.targets(3, e4)
        try:
            m = list(map(base.nearest, base.assemble(matrix, target)))
        except ZeroDivisionError:
            raise base.Open("mass solve") from None
        total = sum(map(abs, m))
        if all(m) and total < J and total*h < H0*J:
            z = (J*H0-total*h)/(J-total)
            try:
                for step in range(8):
                    if max(map(abs, points)) > 2:
                        break
                    f, jac = base.residual(points, m, target)
                    move = base.assemble(jac, f)
                    points = [base.snap(x-y) for x, y in zip(points, move)]
                else:
                    if max(map(abs, points)) <= 2 and contracts(h, points, m, target):
                        counts, code = layout(b, h, z, points, m, target)
            except ZeroDivisionError:
                code = 0
    except base.Open as exc:
        unresolved.append((t, e4, "mirror", str(exc)))
        code = -1
    angles = [base.units(x, base.Z) for x in points] or [0]*4
    return (t, e4, *(m or [0]*4), sum(map(abs, m)), *angles, *counts, code)


def forecasts(rows, limits):
    hits, misses = [], []

    def test(e4, name, passed):
        (hits if passed else misses).append((e4, name))

    for e4 in (0, 1):
        same = [r for r in rows if r[1] == e4]
        last = []
        for i, name in enumerate(("direct", "sum", "shift", "weights")):
            results = [r[i+2] for r in same]
            if 0 in results:
                last.append(None)
                continue
            good = [r[0] for r in same if r[i+2] > 0]
            test(e4, name+" prefix", 0 < len(good) < len(TICKS)
                 and good == list(TICKS[:len(good)]))
            t = max(good, default=-1)
            if i < 3:
                test(e4, name+" last", t == ((2, 140, 160), (1, 80, 80))[e4][i])
            else:
                lo, hi = ((800, 1200), (600, 900))[e4]
                test(e4, name+" last", lo <= t <= hi)
            last.append(t)
        if None not in last:
            test(e4, "improved", max(last[:3]) < last[3])
        tried = [r for r in limits if r[1] == e4]
        failures = [r[0] for r in tried if r[-1] == 1]
        first = min(failures, default=None)
        if all(r[-1] >= 0 for r in tried):
            test(e4, "collision suffix", 0 < len(failures) < len(tried) and
                 all(r[0] in failures for r in tried[-len(failures):]))
            lo, hi = ((1100, 1600), (800, 1300))[e4]
            test(e4, "collision first", first is not None and lo <= first <= hi)

        positive = [r for r in rows if r[1] >= e4]
        negative = [r for r in limits if r[1] <= e4]
        safe = max((r[0] for r in positive if max(r[2:6]) > 0), default=-1)
        lost = min((r[0] for r in negative if r[-1] == 1), default=None)
        assert lost is None or safe < lost
        if all(0 not in r[2:6] for r in positive) and all(r[-1] >= 0 for r in negative):
            test(e4, "width", safe >= 0 and lost is not None and lost-safe <= 600)
            test(e4, "open tick", safe >= 0 and lost is not None and
                 any(safe < t < lost for t in TICKS))
        print("4e", e4, "last", last, "first collision", first,
              "with transfers", safe, lost)
    print("447 predictions", len(hits), "hits", len(misses), "misses", misses)


def save(name, header, rows):
    assert all(type(x) is int for row in rows for x in row)
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    assert base.grid(10) == 97 and base.snap(P) == base.snap(P+F(1, base.W))
    assert sum(map(abs, base.SIMPLE)) == W0
    assert sum(i*abs(x) for i, x in enumerate(base.SIMPLE, 1)) == F(2792, 1000)
    a, b, c = base.SIMPLE
    assert [1000*x for x in (1+2*b, -a+9*c, -4*b, -12*c)] == [110, -894, 1780, -1008]
    assert angle_error(P/2, base.SIMPLE)[0] > 0

    unresolved = []
    upper = [row for t in TICKS for row in spacing(t, unresolved)]
    lower = [mirror(t, e4, unresolved) for t in TICKS if t == 0 or t >= 600
             for e4 in (0, 1)]
    assert len(upper) == 58 and len(lower) == 34
    assert all(x[-3:] == y[-3:] for x, y in zip(upper[::2], upper[1::2]))
    save("spacing.csv", "t e4 direct sum shift weights A1 A2 A3", upper)
    save("limits.csv", "t e4 m0 m1 m2 m3 S w0 w1 w2 w3 high97 low97 high98 low98 code",
         lower)
    forecasts(upper, lower)
    print("447 unresolved", len(unresolved), unresolved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
