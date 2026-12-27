"""Audit the stored enclosures. Pass --replay to check every rounded trajectory."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal, Inexact, localcontext
from fractions import Fraction as Q
from functools import lru_cache
import importlib.util
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"115-protect"/"check.py"
if not SOURCE.is_file():
    SOURCE = HERE/"check115.py"
spec = importlib.util.spec_from_file_location("check115", SOURCE)
proof = importlib.util.module_from_spec(spec)
spec.loader.exec_module(proof)

MASKS = {"A": 1+2+64+1024+4096+524288,
         "B": 1+64+128+4096+65536+33554432,
         "C": 1+4+32+4096+1048576+8388608,
         "D": 1+4+32+512+4096+2097152}
L = 216
N = 3456
H, D, G = Q(1, 16), Q(1, 40), Q(".06")
Z = 2**40
END = 6000


def data(name):
    with (HERE/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def mark_test():
    for width in range(1, 9):
        hist = []
        for bits in MASKS.values():
            assert bits.bit_count() == 6
            hist.append(Counter(((bits | (bits << 27)) >> j) % (1 << width) for j in range(27)))
        a, b, c, d = hist
        assert (a+d == b+c) == (width <= 7)
        assert (a == b) == (c == d) == (width < 7)
        if width == 7:
            for j in range(128):
                expected = 0 if j & ~81 else 2*(j.bit_count() % 2)-1
                assert a[j]-b[j] == c[j]-d[j] == expected
    for x, y in ("AB", "CD"):
        for k in range(27):
            def pairs(bits):
                return (bits & ((bits | (bits << 27)) >> k)).bit_count()
            assert pairs(MASKS[x]) == pairs(MASKS[y])


def ceil_root(q):
    a, b = q.numerator, q.denominator
    v = isqrt(a*b)//b
    return v+int(v*v*b != a)


def up(a, b):
    return (a+b-1)//b


def parameters(tick):
    return (6, 4, 2)[min(2, tick//800)]


@lru_cache(None)
def coeff(lam):
    a = Q(21, 25)-Q(lam, 6400)
    k = 4*a+D*D*lam
    change = ceil_root(Z**2*(1+Q(2, 6400)/a))
    growth = ceil_root(Z**2*D**2*k/(4*a*a*lam))
    position = ceil_root(Z**2*k/(2*H*a*lam))
    forcing = ceil_root(L*Q(4003, 4000)**2/(4*D**2*a))
    return change, growth, position, forcing


def precision(bits, step):
    return bits if bits == 128 else bits-max(0, step)//5


def budget(bits, caps, saved=None):
    bound = ceil_root(L/(8*D**2))
    least = bits
    for i in range(END+1):
        p = precision(bits, i)
        assert p > 80
        if i in (800, 1600):
            bound = up(bound*coeff(parameters(i-1))[0], Z)
        lam = parameters(i)
        _, growth, position, forcing = coeff(lam)
        # Largest k with 2^k times the pointwise bound at most one.
        v = position*bound
        k = p+40-v.bit_length()+int(v & (v-1) == 0)
        assert 2**(p+40) >= (v << k) and (v << (k+1)) > 2**(p+40)
        least = min(k, least)
        if k < 80 or i == END:
            return i, least
        limit = caps[i]
        assert 0 < limit < 256*65536
        effect = max(65536*(lam+1), 3*limit-65536*(1+lam))
        scale = 2**(p-precision(bits, i+1))
        bound = up(bound*(65536*Z+effect*growth), 65536*Z*scale)+forcing
        if saved is not None:
            row = saved[i]
            assert int(row["tick"]) == i and int(row["bits"]) == bits
            assert int(row["energy_bits"]) == bound.bit_length() and int(row["safe_bits"]) == k
    raise AssertionError("Missing last step")


def profile(mask, bits):
    """Compute the initial pulse from integer coefficients on all grid points."""
    # The common denominator 128^5 disappears after normalizing.
    side = []
    for j in range(128):
        u = min(2*j+1, 255-2*j)
        side.append(u**3*(10*128**2-15*u*128+6*u*u))
    w = [v if mask >> j & 1 else 0 for j in range(27) for v in side]
    total = sum(w)
    variance = N*sum(v*v for v in w)-total*total
    scale = (1 << bits)*11*4003
    divisor = variance*(5*40*4000)**2
    # Check both neighboring half-integers with the correct signed tie policy.
    @lru_cache(None)
    def quantized(x):
        num = (total-N*x)*scale
        u = num*num
        r = isqrt(4*u//divisor)
        if num < 0:
            r = -((r+1)//2)+int(r % 2 and r*r*divisor == 4*u)
        else:
            r = (r+1)//2
        return r
    y = [quantized(v) for v in w]
    return ([1 << bits]*N, y), ([1 << bits]*N, [0]*N)


def step(b, u, p0, p1, p2):
    """Recompute the centered difference equation with the full cubic numerator."""
    old, imag = b
    x, y = u
    den = 2*p1
    r = 2*p1+p1-p2
    half = 1 << (r-1)
    last = 7994//(1 << (p0-p1))
    top = 1 << den
    X, Y = [], []
    peak = 0
    for j in range(N):
        j1 = (j+1) % N
        a, c = x[j], y[j]
        d2 = a*a+c*c
        if d2 > peak:
            peak = d2
        f = (top-d2)*5
        g = 13440*a+1280*(x[j-1]+x[j1])-last*old[j]
        k = 13440*c+1280*(y[j-1]+y[j1])-last*imag[j]
        X.append(((((g << den)+f*a)//8006)+half) >> r)
        Y.append(((((k << den)+f*c)//8006)+half) >> r)
    return (X, Y), up(peak*65536, top)+1


def check_candidates(points, next_points, rows):
    """Independent exclusions, using a common sign on both time layers."""
    X, Y = points
    U, V = next_points
    signs = [(int(x > 2 and u > 2) | 2*int(x < -2 and u < -2) |
              4*int(y > 2 and v > 2) | 8*int(y < -2 and v < -2))
             for x, y, u, v in zip(X, Y, U, V)]
    bound = 1 << 32
    for j in range(N):
        k = (j+1) % N
        if not ((U[j] > bound and U[k] > bound) or (U[j] < -bound and U[k] < -bound)
                or (V[j] > bound and V[k] > bound) or (V[j] < -bound and V[k] < -bound)):
            u, v = U[j], V[j]
            dx, dy = U[k]-u, V[k]-v
            dot = u*dx+v*dy
            dist = dx*dx+dy*dy
            if -dist < dot < 0:
                sq = u*u+v*v-up(dot*dot, dist)
            else:
                sq = min(u*u+v*v, U[k]**2+V[k]**2)
            bound = min(bound, isqrt(sq))
        if not signs[j] & signs[k]:
            actual = (X[j], Y[j], U[j], V[j], U[k], V[k], X[k], Y[k])
            assert actual == rows.pop(j)
    assert not rows
    return max(0, bound-3)


def start(case, bits, control):
    b, u = profile(MASKS[case], bits)
    # The old imaginary part fixes the unrounded first step.
    residual = [abs(7994*y+8006*((4003-7994*y)//8006)) for y in b[1]]
    assert max(residual) == int(control["first_defect"]) > 0
    return b, u


def replay(case, control, rows=None, patch=None, states=None):
    p = int(control["bits"])
    steps = int(control["tick"])
    b, u = start(case, p, control)
    limits = []
    last = ([Z]*N, [0]*N)
    for i in range(steps):
        prev, now, after = (precision(p, j) for j in (i-1, i, i+1))
        v, cap = step(b, u, prev, now, after)
        limits.append(cap)
        if rows is not None:
            assert cap == int(rows[i]["cap"])
            current = tuple([k >> (after-40) for k in channel] for channel in v)
            chord = check_candidates(last, current, patch.pop(i+1, {}))
            assert chord == int(rows[i]["next_chord_units"])
            last = current
        b, u = u, v
        if p > 128 and (i+1) % 1000 == 0:
            print("119 independent replay", case, p, i+1, flush=True)
    assert budget(p, limits) == (steps, int(control["safe_bits"]))
    if rows is not None:
        assert not patch
        for pair, side, q in ((b, "old", now), (u, "current", after)):
            cells = [[(1+((2*Z*k) >> q))//2 for k in channel] for channel in pair]
            assert list(zip(*cells)) == states[side]


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def diff(a, b):
    return a[0]-b[0], a[1]-b[1]


def known(a, b, lim):
    area = det(a, b)
    error = lim*(sum(map(abs, a+b))+2*lim)
    return 1 if area > error else -1 if area < -error else 0


def inspect(corners, limit, depth):
    axes = [(1, 0), (0, 1), *corners]
    for p, q in combinations(corners, 2):
        x, y = diff(p, q)
        axes.append((-y, x))
    for nx, ny in axes:
        values = [nx*x+ny*y for x, y in corners]
        gap = limit*(abs(nx)+abs(ny))
        if min(values) > gap or max(values) < -gap:
            return 0, 0, 0, depth
    sign = known(corners[0], corners[1], limit)
    for i, b in enumerate(corners):
        a = corners[i-1]
        c = corners[(i+1)%4]
        if (not sign or known(b, c, limit) != sign
                or known(diff(c, b), diff(a, b), 2*limit) != sign):
            break
    else:
        return int(sign == 1), int(sign == -1), 0, depth
    if depth == 8:
        return 0, 0, 1, depth
    # Generate child vertices by evaluating the bilinear formula.
    def value(t, s):
        coeff = ((2-t)*(2-s), t*(2-s), t*s, (2-t)*s)
        return tuple(sum(a*p[j] for a, p in zip(coeff, corners)) for j in (0, 1))
    pieces = []
    for i in range(2):
        for j in range(2):
            points = [value(i, j), value(i+1, j), value(i+1, j+1), value(i, j+1)]
            pieces.append(inspect(points, 4*limit, depth+1))
    positive, negative, unresolved, depths = zip(*pieces)
    return sum(positive), sum(negative), sum(unresolved), max(depths)


def count_events(rows, summary, detail):
    by_tick = defaultdict(dict)
    totals = Counter()
    changes = Counter()
    last = 0
    for row in rows:
        tick, site = int(row["tick"]), int(row["site"])
        assert 0 < tick <= END and 0 <= site < N and site not in by_tick[tick]
        assert row["bits"] == summary["bits"]
        flat = tuple(int(row[v+axis]) for v in "abcd" for axis in "xy")
        by_tick[tick][site] = flat
        vertices = list(zip(flat[::2], flat[1::2]))
        assert all(min(channel) <= 2 and max(channel) >= -2 for channel in zip(*vertices))
        *counts, depth = inspect(vertices, 2, 0)
        assert depth == int(row["depth"])
        labels = ("positive", "negative", "unresolved")
        assert [int(row[k]) for k in labels] == counts
        totals.update(dict(zip(labels, counts)))
        changes[tick] += counts[0]-counts[1]
        if sum(counts[:2]):
            last = max(last, tick)
    assert len(rows) == int(summary["candidates"])
    assert totals["unresolved"] == 0
    assert all(v == int(summary[k]) for k, v in totals.items())
    assert last == int(summary["last_tick"])
    w = [0]
    for i in range(1, END+1):
        w.append(w[-1]+changes[i])
    assert w[-1] == int(summary["winding"])
    if detail:
        earlier = {"A": (86, 86, 1688), "B": (85, 84, 1652),
                   "C": (95, 95, 1873), "D": (94, 94, 1606)}
        match = earlier[summary["case"]] == (totals["positive"], totals["negative"], last)
        print(summary["case"], totals, "last", last, "winding", w[-1], "matches 103", match)
    return by_tick, w


def terminal(row, states, control):
    assert set(states) == {"old", "current"}
    with localcontext() as ctx:
        ctx.prec = 400
        ctx.traps[Inexact] = True
        def values(label):
            return [(Decimal(x)/Z, Decimal(y)/Z) for x, y in states[label]]
        u, b = values("current"), values("old")
        total, distance, winding, (A, K, G0) = proof.measure(u, b, Decimal(".0625"), Decimal(".025"))
        reflected = proof.measure(u[::-1], b[::-1], Decimal(".0625"), Decimal(".025"))
        assert reflected == (total, distance, -winding, (A, K, G0))
    e = Q(1, Z)
    r = e*(2*A+e)
    err = L*(2*e*(K+e)/D**2+2*e*(G0+e)/H**2+(2*(1+A*A)*r+r*r)/4)
    assert winding == int(row["winding"]) == -int(control["mirrored_winding"])
    assert total == Q(row["energy"]) and err == Q(row["error"])
    nums = {k: Q(v) for k, v in row.items() if k != "case"}
    first, second = proof.audit(nums, L, H, D, G, winding, total+err, distance-e)
    assert int(row["certified"]) == int(control["mirrored_ok"]) == 1
    assert (first or second) and distance > e


def grouped(name):
    out = defaultdict(list)
    for row in data(name):
        out[row["case"]].append(row)
    assert set(out) == set(MASKS)
    return out


def verify(exhaustive, detail):
    mark_test()
    summary, traces, patches, fields, checks = [
        grouped(file) for file in ("trials", "envelope", "patches", "states", "controls")]
    curves = []
    for case in MASKS:
        row, = summary[case]
        bits = int(row["bits"])
        assert int(row["ticks"]) == END
        profile_rows = traces[case]
        caps = [int(r["cap"]) for r in profile_rows]
        assert len(caps) == END and max(caps) == int(row["peak_cap"])
        assert all(0 <= int(r["next_chord_units"]) < 2**32 for r in profile_rows)
        assert budget(bits, caps, profile_rows) == (END, int(row["safe_bits"]))
        assert int(row["safe_bits"]) >= 80
        stats = checks[case]
        assert [int(r["bits"]) for r in stats] == [128, 1536, 2048, 2560][:len(stats)]
        assert bits == int(stats[-1]["bits"]) and len(stats) >= 2
        for failure in stats[:-1]:
            assert int(failure["safe_bits"]) < 80 and int(failure["tick"]) <= END
            assert not failure["mirrored_winding"] and not failure["mirrored_ok"]
            if exhaustive or int(failure["bits"]) == 128:
                replay(case, failure)
        success = stats[-1]
        assert int(success["safe_bits"]) == int(row["safe_bits"]) and int(success["tick"]) == END
        start(case, bits, success)
        states = {u["side"]: list(zip(*[list(map(int, u[c].split())) for c in ("real", "imag")],
                                      strict=True)) for u in fields[case]}
        assert len(fields[case]) == 2 and all(len(x) == N for x in states.values())
        terminal(row, states, success)
        by_tick, curve = count_events(patches[case], row, detail)
        curves.append(curve)
        if exhaustive:
            replay(case, success, profile_rows, by_tick, states)
    ab, cd = ([x-y for x, y in zip(trace, partner)] for trace, partner in
              ((curves[0], curves[1]), (curves[2], curves[3])))
    hit = [next(((i, v) for i, v in enumerate(gaps) if v), None) for gaps in (ab, cd)]
    mismatch = next(((i, x, y) for i, (x, y) in enumerate(zip(ab, cd)) if x != y), None)
    if detail:
        match = hit == [(967, 1), (967, 1)] and mismatch == (1157, 0, -1)
        print("119 onset", hit, "first disagreement", mismatch, "matches 103", match)
    wind = [v[-1] for v in curves]
    assert wind == [0, 1, 0, 0]
    print("119  Verified four terminal boxes and error bounds",
          "with independent full replay" if exhaustive else "conditional on trajectory summaries")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    csv.field_size_limit(1_000_000)
    verify("--replay" in sys.argv, "--details" in sys.argv)
