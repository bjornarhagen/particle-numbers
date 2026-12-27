"""Cone energy and two-mode estimates of the variational threshold."""
import csv
from fractions import Fraction as Q
from math import ceil, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNIT = 1 << 64


def rows(folder, table, alias=None):
    path = ROOT/((alias or table)+".csv")
    if not path.exists():
        path = ROOT.parent/folder/(table+".csv")
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def save(name, fields, records):
    with (ROOT/(name+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(records)


def bounds(seq, **criteria):
    r, = [r for r in seq if all(r[key] == str(value) for key, value in criteria.items())]
    a, b = Q(r["lower"]), Q(r["upper"])
    assert a <= b
    return a, b


def sqrt_up(x):
    n = ceil(x*UNIT**2)
    return Q(isqrt(n-1)+1, UNIT) if n else Q(0)


def cone():
    source = []
    for r in rows("156-persist", "steps"):
        if r["id"] != "2":
            continue
        assert int(r["step"]) == len(source)+1
        source.append([Q(int(r[k]), 2**160) for k in ("upper", "lower")])
        if len(source) == 78:
            break
    assert len(source) == 78
    for m in map(Q, (1, "1.5", 2, "2.5")):
        g = 1
        for j, (u, low) in enumerate(source, 1):
            assert 0 <= low <= u <= 36
            radius = u+Q(1, 64)
            shift = Q(17, 16)+m*m
            lam = max(0, max(shift-low+Q(1, 64), 3*radius-shift)/(2*m)-Q(1, 4))
            assert lam < 128
            g = Q(ceil(UNIT*g*((Q(128)+lam)/(128-lam))**4), UNIT)
            yield m, j, radius, 4*sqrt_up(radius), max(Q(17, 16), 3*radius-Q(17, 16)), lam, g


def terms():
    source = list(rows("183-slips", "nodes"))
    k = bounds(source, test="curvature")
    s = bounds(source, test="slope")
    p = bounds(rows("209-curvature", "bounds", "curvature_bounds"),
               quantity="P", pieces=8, edges=2)
    d = bounds(rows("196-cap", "constants"), item="d")
    assert max(k) < 0 and max(p) < 0 and min(s) > 0 and min(d) > 0
    nlo = (2*p[0]*s[1]-4*k[1])/d[1]
    nhi = (2*p[1]*s[0]-4*k[0])/d[0]
    assert 0 < nlo <= nhi
    det = bounds(rows("199-imaginary", "controls", "tangent_controls"), moving=1, slabs=16)
    assert det[0] > 0
    slopes = list(rows("199-imaginary", "slopes"))
    a, b = [max(map(abs, bounds(slopes, freq=f, slabs=16, moving=1, test="B")))
            for f in (0, 4)]
    assert 2*71**2 > 100**2
    floor = {sigma: det[0]/sqrt_up(b*b+q*a*a)
             for sigma, q in [(0, Q(1, 2)), (Q(1, 2), Q(71, 100))]}
    conversion = {}
    for slabs in (1, 16):
        data = [r for r in rows("199-imaginary", "quadrature") if
                r["freq"] == "0" and int(r["slabs"]) == slabs]
        assert [int(r["step"]) for r in data] == list(range(1, 79))
        central = sum(Q(r["spatial"]) for r in data)
        error = sum(Q(r["spatial_error"]) for r in data)
        assert error >= 0
        conversion[slabs] = 4*(abs(central)+error)
    return nlo, nhi, floor, conversion, -k[1], s[0]


def comparison(name, j, x, y, want):
    return name, j, x, y, int(want), int(x > y), int((x > y) == want and x != y)


def thresholds(ledger):
    nlo, nhi, floor, conversion, curv, slope = terms()
    for slabs, z in conversion.items():
        for mass in sorted({r[0] for r in ledger}):
            section = [r[3:] for r in ledger if r[0] == mass]
            for i in range(5):
                theta = Q(i, 4)
                rate = (1-theta)*z/slope
                a = theta*z/curv
                total = sum(g*g*((x+a*y)**2/mass**2+rate**2)
                            for x, y, _, g in section)
                cap = sqrt_up(total*Q(22, 28))
                for sigma, lower in floor.items():
                    assert lower <= cap
                    yield (slabs, mass, theta, sigma, z, lower, cap, nlo, nhi,
                           nlo/cap, nhi/lower)


def tests(ledger):
    groups = {(r[0], r[1], r[2]): r[-2] for r in ledger if r[3] == 0}
    base = groups[16, Q("1.5"), Q("0.5")]
    for n, i, want in ((1, 2, False), (16, 0, False), (16, 2, True), (16, 4, False)):
        result = groups[n, Q("1.5"), Q(i, 4)]
        yield comparison("threshold_"+str(n), i, result, Q("0.00046"), want)
    for i in (0, 4):
        yield comparison("endpoint", i, base, groups[16, Q("1.5"), Q(i, 4)], True)
    yield comparison("best", 0, max(groups.values()), base, True)
    for sigma, goal in [(0, Q("4.71")), (Q("0.5"), Q("4.86"))]:
        upper, = {r[-1] for r in ledger if r[3] == sigma}
        yield comparison("ceiling", sigma, upper, goal, False)

    v, p, k, s, d = map(Q, ("-.375", "-2.5", "-.5", ".125", ".3"))
    size = abs((k-p*s/2)/v)
    limit = d*(v-p)/(2*v*v)
    for j in range(1, 21):
        width = Q(1, 2**j)
        rho = width**3
        r = p-rho
        w = v-rho
        shift = -r/(2*w)
        diff = (shift+p/(2*v))*d/rho
        local = (-(r+width**4)/(2*w)-shift)*d/rho
        assert diff == limit*v/w
        yield comparison("limit", j, diff, limit, False)
        yield comparison("curvature", j, diff, size, True)
        yield comparison("fixed", j, abs(diff), width, True)
        yield comparison("local", j, abs(local), width, False)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    record = list(cone())
    result = list(thresholds(record))
    save("cone", "mass step radius value operator rate growth", record)
    save("bounds", "slabs mass theta sigma Z S_lower S_upper numerator_low numerator_high "
         "cost_low cost_high", result)
    save("controls", "test index x y predict_gt observed_gt passed", tests(result))
