"""Cover the half-weight wave and bound the late zero from imported witnesses."""
import csv
import hashlib
import sys
from fractions import Fraction as Q
from pathlib import Path


HERE = Path(__file__).resolve().parent
for module, source in [("series.py", "395-oneleft"), ("singlezero.py", "399-singlezero")]:
    if not (HERE/module).exists():
        sys.path.insert(0, str(HERE.parent/source))
import series
import singlezero as grids


G, S, T, F, X = 2**96, 5*2**96, 2**48, 8192, 262144
SCALE = 8*S*(2*F)**18
STEPS = 320
M = range(-192, 193)
MISSES = []


def test(label, ok):
    if not ok:
        MISSES.append(label)
    return ok


def source(study, filename, digest, header, count):
    path = HERE/filename
    if not path.is_file():
        path = HERE.parent/study/filename
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest
    reader = csv.reader(data.decode("ascii").splitlines())
    assert next(reader) == header.split()
    rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == count and all(len(r) == len(header.split()) for r in rows)
    return rows


def inputs():
    cut = source("440-midpoint", "handoff.csv",
                 "5e100c9c5d05c1e6203a8e5d657c8fa3f76dbc1d20a2b794c1b84c1282fd5fe4",
                 "case m field step_velocity", 385)
    assert [r[:2] for r in cut] == [(0, m) for m in M]
    steps = source("443-equal", "steps.csv",
                   "327c44efdf2471f1cc93695a8d88f1dee1a65d34a1fbc73e2053215ca3cd454b",
                   "n b v e0 e1 e2 j d2 peak cap complete96 finite96 k96 fit24 transfer24 slack24",
                   352)
    assert [r[0] for r in steps] == list(range(1, 353))
    return [r[2] for r in cut], [r[3] for r in cut], steps[:STEPS]


def constants():
    series.check_packing()
    assert (series.M, series.P, series.S) == (192, 18, S)
    assert (grids.M, grids.P, grids.S, grids.FIELD) == (192, 18, S, 2**40)
    assert (grids.GRID, grids.T, grids.X, grids.TIME, grids.SLOPE) == (G, F, X, T, SCALE)
    log16 = 8*sum(Q(1, j*3**j) for j in range(1, 49, 2))+Q(9, 49*3**49)
    rate = Q(".46645")
    assert log16 < 6*rate and log16 < 4*Q(".694")
    assert 51*Q(".694") < Q("35.5") == Q(120-6+28, 4)
    assert 5*(Q(1, 2)+Q(1, 4)+1)/16 < 1
    assert Q(".17")*(10+Q(1, 4)+28) < 7 and 7+2+Q("1e-17") < 10
    assert 3*Q("1.2")**2-Q(17, 16) < 8
    assert 8*Q("2e-19")/(rate+Q(1, 4)) < Q("3e-18")
    assert Q("3e-18")+Q("1e-17") < Q("2e-17")
    assert 3*(2+Q(1, 32))**2-Q(17, 16) < 12
    assert Q(10+10**12, 2**51) < Q(".0009")
    assert Q(10+10**14, 2**51) < Q(".045")


def up(x):
    return -(-G*x//1)


def bounds(steps):
    k = up(Q("2e-17"))
    for step in steps:
        e0, e1, e2, j, _, _, cap, complete, y = step[3:12]
        assert 0 < cap <= 2*S and 0 < complete <= y and 32*y < G
        assert min(e0, e1, e2, j) >= 0
        u = Q(e0+e1+64*e2, 64*S**3)
        k = up(Q(k, G)+(12*Q(y, G)+u)/8)
        yield y, k


def advance(field, speed, steps):
    rows, boxes, axis = [], [], []
    for n, (y, k) in enumerate(bounds(steps), 1):
        w = series.propose(field, speed)[0]
        assert len(w) == 19 and w[:2] == [field, speed]
        assert all(len(r) == 385 and all(abs(x) <= 2*S for x in r) for r in w)
        assert sum(sum(map(abs, r)) for r in w[1:]) == steps[n-1][2]
        field = [sum(col) for col in zip(*w)]
        speed = [sum(a*x for a, x in enumerate(col)) for col in zip(*w)]
        shifted = [[(-x if m % 2 else x) for m, x in zip(M, r)] for r in w]
        axis.append(([sum(r) for r in shifted],
                     [sum(m*x for m, x in zip(M, r)) for r in shifted]))
        sums = grids.weights(shifted)
        leaves = grids.cover(n, shifted, y, sums[0], sums[1])
        rows.append((n, y, k, *sums, len(leaves), sum(leaf[-1] == 0 for leaf in leaves)))
        boxes.extend(leaves)
        if n % 20 == 0:
            print("449 covered", n, "steps with", len(boxes), "leaves", flush=True)
        del shifted, w
    assert len(rows) == STEPS
    return rows, boxes, axis


def locate(axis):
    def sign(tick):
        index, tau = divmod(tick*8, T)
        return sum(x*tau**j*T**(18-j) for j, x in enumerate(axis[index][0]))

    lo, hi = 28*T, 32*T
    if not test("axis signs", sign(lo) > 0 > sign(hi)):
        return 0, 0
    while hi-lo > 1:
        mid = (lo+hi)//2
        value = sign(mid)
        if value > 0:
            lo = mid
        elif value < 0:
            hi = mid
        else:
            lo = hi = mid
    assert (lo == hi and sign(lo) == 0) or (hi-lo == 1 and sign(lo) > 0 > sign(hi))
    return lo, hi


def compare(p, q, a, b, y, k, bracket):
    delta = p*q-a*b
    print("449 axial and cross bounds", p, q, a, b)
    test("p forecast", p > Q(".05"))
    test("q forecast", q > Q(".3"))
    if not test("inverse", min(p, q, delta) > 0):
        return
    t2, x2 = q*q+a*a, p*p+b*b
    large = max(t2, x2)
    test("sigma forecast", Q(".045")**2*large < delta**2)
    for label, peak in (("complete", 0), ("finite 10^12", 10**12), ("finite 10^14", 10**14)):
        incoming = Q(10+peak, 2**51) if peak else 0
        test(("transverse", label), (k+incoming+y/4)**2*large < delta**2)
    if bracket[0]:
        spare = Q("1e-5")-Q(bracket[1]-bracket[0], T)
        test("time width", spare > 0 and 4*y*y*t2 < (spare*delta)**2)
        test("position width", 4*y*y*x2 < Q("1e-10")*delta**2)


def assemble(rows, boxes, axis):
    bracket = locate(axis)
    print("449 reference bracket in 2^-48", bracket)
    test("cover size", len(boxes) < 75000)
    unresolved = [r for r in boxes if not r[-1]]
    print("449 unresolved cells", len(unresolved))
    if not test("nonempty hull", unresolved):
        return [(*r, 0, 0, 0, 0, 0, *(bracket if r[0] == 1 else (0, 0))) for r in rows]
    lo = min((n-1)*F+i for n, i, *_ in unresolved)
    hi = max((r[0]-1)*F+r[2] for r in unresolved)
    edge = max(r[4] for r in unresolved)
    rho = Q(176*edge, 7*X)
    test("chart", 0 < edge < X)
    test("late interval", 28*8*F < lo < hi < 32*8*F)
    test("interval length", 32*(hi-lo) < 8*F)
    test("position extent", 1024*rho < 1)
    test("bracket inclusion", lo*T <= bracket[0]*8*F <= bracket[1]*8*F <= hi*T)
    output, factors = [], []
    for row, (values, modes) in zip(rows, axis):
        n, y, k, _, _, d, c, h, _, _ = row
        offset = (n-1)*F
        i, j = max(0, lo-offset), min(F, hi-offset)
        extra = (0, 0, 0, 0, 0)
        if i < j:
            power = i+j
            dt = 64*sum(z*values[z]*power**(z-1)*(2*F)**(19-z) for z in range(1, 19))
            dx = sum(v*power**z*(2*F)**(18-z) for z, v in enumerate(modes))
            extra = (i, j, edge, dt, dx)
            half = Q(j-i, 16*F)
            a, b = rho*h/(64*S), rho*c/S
            p = -Q(dt, SCALE)-64*half*d/S-b
            q = Q(dx, SCALE)-half*c/S-a
            factors.append((p, q, a, b, Q(y, G), Q(k, G)))
        output.append((*row, *extra, *(bracket if n == 1 else (0, 0))))
    p, q, a, b, y, k = zip(*factors)
    compare(min(p), min(q), max(a), max(b), max(y), max(k), bracket)
    return output


def save(filename, header, rows):
    with (HERE/filename).open("w", encoding="ascii", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    rows, boxes, axis = advance(*inputs())
    output = assemble(rows, boxes, axis)
    assert len(output) == STEPS and sum(r[8] for r in output) == len(boxes)
    save("boxes.csv", "n i j l r real40 imag40 clear", boxes)
    save("errors.csv", "n y96 k96 b a d c h leaves unresolved start stop edge dt dx lo48 hi48",
         output)
    print("449 misses", MISSES)


if __name__ == "__main__":
    main()
