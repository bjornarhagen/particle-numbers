"""Construct explicit block counts for the two binary continuum examples."""
import csv
from fractions import Fraction as F
from math import ceil, factorial, isqrt, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
PI = F(22, 7)
Q = 1 << 128
MASSES = (2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 24)  # quarters
PARAMS = {153: (63, 2*PI, 32, F(61, 2000), 8), 156: (27, 8*PI, 16, F(1, 4), 1024)}


def source(number, name):
    local = HERE/("steps153.csv" if number == 153 else name)
    if local.is_file():
        return local
    return HERE.parent/("153-odd" if number == 153 else "156-persist")/name


def write(name, fields, rows):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def read(name):
    csv.field_size_limit(1_000_000)
    with name.open(newline="") as stream:
        yield from csv.DictReader(stream)


def constants():
    yield "short", F(1, 8)+F(1, 32), F(".175")
    eps = F(1, 1024)
    yield "radius", (12+eps)*eps, F(1, 64)
    yield "long", 2*eps, F(".02")
    yield "protected", F(".897"), F(".939")-F("1.5")*F(".02")
    yield "amplitude", 2*(6+eps), 13
    yield "initial", 4*PI*27**2*F(466, 6237), 700
    yield "decay", 22000, sum(F(10**k, factorial(k)) for k in range(31))
    yield "cubic", 8*PI*13/(4*512**3), F(1, 10**6)
    yield "cross_square", F(1, 4)*16*PI/1024**2, F(".0035")**2
    yield "smooth", F(".897"), F(".948")**2
    a = F(".897")+F(700, 22000)+F(1, 10**6)+F(".0035")*(F(".5")+F(".948"))
    yield "energy", a/(1-F(".0035")/2), F(".939")


def short():
    S = 1 << 64
    out = []
    for row in read(source(153, "steps.csv")):
        if row["id"] != "2":
            continue
        assert int(row["step"]) == len(out)+1
        total = sum(abs(int(x)) for x in row["coefficients"].split())
        out.append((F(0), (F(total, S)+F(1, 8))**2, F(int(row["residual"]), 1000*S**3*32)))
    assert len(out) == 48
    return out


def long():
    # Extend the exact 156 polynomial from its final join to time 20.
    driver = run_path(str(source(156, "persist.py")))
    S = 1 << 80
    denom = 16*S**3*16*lcm(*range(1, 50))
    out = []

    def append(U, V, integral):
        assert 0 <= V <= U <= 36*S*S
        out.append((max(F(0), F(V, S*S)-F(1, 64)), F(U, S*S)+F(1, 64), F(integral, denom)))

    for row in read(source(156, "steps.csv")):
        if row["id"] == "2":
            assert int(row["step"]) == len(out)+1
            append(int(row["upper"]), int(row["lower"]), int(row["integral"]))
            last = row["coefficients"]
    assert len(out) == 208
    flat = list(map(int, last.split()))
    assert len(flat) == 257*17
    start = [flat[i:i+257] for i in range(0, len(flat), 257)]
    wave, slope = driver["join"](start)
    evidence = []
    for tick in range(209, 321):
        poly, costs = driver["build"](128, 16, 16, S, wave, slope)
        append(*costs)
        evidence.append((tick, *costs, " ".join(str(x) for row in poly for x in row)))
        wave, slope = driver["join"](poly)
        if tick % 16 == 0:
            print("168 continued to", tick//16, flush=True)
    write("propagation", "step upper lower integral coefficients", evidence)
    return out


def setup(study, intervals):
    gain, L, H, alpha, cutoff = PARAMS[study]
    roots = []
    for mass in MASSES:
        m = F(mass, 4)
        x = Q**2*(1/(m*m)+L/(2*m))
        roots.append(isqrt((x.numerator-1)//x.denominator)+1)
    result = []
    for lo, hi, integral in intervals:
        def slope(m):
            shift = 1+alpha**2+m*m
            return max(shift-lo, 3*hi-shift)
        factors = []
        for mass in MASSES:
            m = F(mass, 4)
            growth = max(F(0), slope(m)/(2*m)-alpha)
            assert growth < 8*H
            factors.append(ceil(Q*((8*H+growth)/(8*H-growth))**4))
        result.append((ceil(Q*integral), ceil(Q*slope(0)/H), factors))
    return roots, result


def upward(n, d):
    return (n+d-1)//d


def test(study, profiles, N, M, policy):
    gain, L, H, alpha, cutoff = PARAMS[study]
    eta = 9 if policy == "coarse" else F(1, 4)+(F(1, 8*M) if M else 0)
    start = ceil(Q*eta*gain*L/N)
    decay = H/(H+alpha)
    for name, (roots, path) in profiles.items():
        p = start
        bounds = [0]*len(MASSES)
        fixed = MASSES.index(6)
        for tick, (integral, force, factors) in enumerate(path, 1):
            extra = integral+upward(p*force, Q)
            if policy == "fixed":
                y = upward((bounds[fixed]+extra)*factors[fixed], Q)
                bounds[fixed] = y
                error = y*roots[fixed]
            else:
                # Transition to a smaller mass costs no factor. For
                # larger masses, track the minimum incoming Y/m.
                suffix = []
                low = bounds[-1]
                for y in reversed(bounds):
                    low = min(low, y)
                    suffix.append(low)
                best, div = bounds[0], MASSES[0]
                values = []
                for m, y, factor in zip(MASSES, bounds, factors, strict=True):
                    if y*div < best*m:
                        best, div = y, m
                    incoming = min(suffix.pop(), upward(m*best, div))
                    values.append(upward((incoming+extra)*factor, Q))
                bounds = values
                error = min(x*y for x, y in zip(roots, bounds, strict=True))
            if cutoff*(p*Q+error) >= Q*Q:
                return name, tick
            p = upward(p*decay.numerator, decay.denominator)
    return "pass", 0


def threshold(study, profiles, M, policy):
    lo, hi = 0, 2**64
    fail = test(study, profiles, 36*hi, M, policy)
    if fail[1] != 0:
        return 0, 36*hi, *fail
    fail = ("none", 0)
    while hi-lo > 1:
        mid = (hi+lo)//2
        status = test(study, profiles, 36*mid, M, policy)
        if status[1]:
            lo, fail = mid, status
        else:
            hi = mid
    return 36*hi, 36*lo, *fail


def generate():
    write("bounds", "name left right", constants())
    coverage, controls = [], []
    for study, intervals in ((153, short()), (156, long())):
        eps = F(1, PARAMS[study][-1])
        symmetric = [((1-eps)**2, (1+eps)**2, F(0))]*len(intervals)
        profiles = {"forward": setup(study, intervals), "symmetric": setup(study, symmetric)}
        for M in (1, 2, 8, 0):
            n, lo, label, step = threshold(study, profiles, M, "adaptive")
            width = F(1, n) if n else ""
            full = (width+F(1, n*M)) if n and M else width
            coverage.append((study, M, n, lo, label, step, width, full, max(n, 2304) if n else ""))
            print("168 coverage", study, M, n, flush=True)
            for which in ("fixed", "coarse"):
                controls.append((study, M, which, *threshold(study, profiles, M, which)))
            if M:
                label, step = test(study, profiles, 576, M, "adaptive")
                controls.append((study, M, "sample", 576 if not step else 0,
                                 0 if not step else 576, label, step))
    write("coverage", "case M first failed mask step span full joint", coverage)
    write("controls", "case M method pass_size failed mask step", controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Requires assertions.")
    generate()
