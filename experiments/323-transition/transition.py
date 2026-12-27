"""Bound the first variation at each root and test finite contact rules."""
import csv
from fractions import Fraction as F
from math import ceil, factorial, floor
from pathlib import Path
from runpy import run_path


BASE = Path(__file__).resolve().parent
SIX = 10**6


def prior(alias, name):
    local = BASE / alias
    return local if local.is_file() else BASE.parent / "320-moving" / name


def products(centers):
    """Composite Simpson integral of Re Z Im Z, Z = exp(-t/4) times the field."""
    src = run_path(str(prior("moving320.py", "moving.py")))
    Q = src["Q"]
    advance = src["advance"]
    angles = [src["circle"](c) for c in centers]
    numerator = [0]*len(centers)
    errors = [F(0)]*4
    previous = peak = clock = 0
    for h, step, coeff, err in src["trajectory"]():
        assert F(step, h) == clock
        clock += F(1, h)
        peak = max(peak, err)
        if h != previous:
            previous = h
            modes = range(-8*h, 8*h+1)
            factors = src["moments"](h)
            # Each factor in the product carries one copy of the damping.
            bases = {n: src["phase"](-1, -n, 64*h) for n in modes}
            pos = {n: (Q, 0) for n in modes}
            for n in modes:
                for _ in range(16*step):
                    pos[n] = advance(pos[n], bases[n])
        fields = [[[0, 0] for _ in src["BASIS"]] for _ in centers]
        raw = [0]*5
        angular = 0
        for i, n in enumerate(modes):
            poly = coeff[i::len(modes)]
            for a, row in zip(poly, factors[abs(n)], strict=True):
                angular += abs(n*a)
                for m, scale in enumerate(row):
                    raw[m] += abs(a)*scale
            x, y = pos[n]
            for j, basis in enumerate(src["BASIS"]):
                if j:
                    x, y = advance((x, y), bases[n])
                v = sum(a*b for a, b in zip(poly, basis))
                for field, circle in zip(fields, angles):
                    co, si = circle[n]
                    field[j][0] += v*(co*x-si*y)
                    field[j][1] += v*(co*y+si*x)
            pos[n] = x, y
        src["step_bounds"](errors, raw, angular, h)
        for i, field in enumerate(fields):
            total = sum(w*x*y for w, (x, y) in zip(src["WEIGHTS"], field))
            numerator[i] += total*(16//h)
    assert clock == 72 and peak > 0
    den = src["TIME"]*(src["UNIT"]*Q**2)**2
    return [F(n, den) for n in numerator], errors, F(12*33*peak, 32*2**128)


def constants():
    rho = F(".96824583"), F(".96824584")
    assert rho[0]**2 < F(15, 16) < rho[1]**2
    assert (15+2*F(".06"))**2 < 229 < (15+2*F(".07"))**2
    assert (15+16*F(".09")**2)**2 < 229 < (15+16*F(".10")**2)**2
    assert sum(F(18**i, factorial(i)) for i in range(51)) > 60000000
    assert (F(9, 5)/60000000)**2 < F(1, 10**12)

    def bound(b, a, c, den):
        return b/2*(a/(den**2+F(1, 16))+c/(den**2+F(9, 16)))

    lo = bound(F(".15"), F("1.06"), F(".93"), F(".16"))
    hi = bound(F(".16"), F("1.07"), F(".94"), F(".15"))
    return rho, (lo, hi)


def thresholds():
    (r0, r1), (d0, d1) = constants()
    with prior("roots320.csv", "roots.csv").open(newline="") as f:
        roots = list(csv.DictReader(f))
    assert [r["root"] for r in roots] == ["a", "b"]
    values, (_, ei, mass, mt), delta = products([F(r["center"]) for r in roots])
    for row, w in zip(roots, values, strict=True):
        radius = F(int(row["radius9"]), 10**9)
        lo, hi = [F(int(row[k]), SIX) for k in ("lower6", "upper6")]
        assert 0 < radius < F(1, 10**5) and lo < hi < 0
        pad = ei+delta*(mass+72*delta)+radius*mt+F(1001, 10**12)
        pairs = [(w-pad, w+pad), (hi**2/r1, lo**2/r0),
                 ((lo-F(1, 4))/r0, (hi-F(1, 4))/r1),
                 (-2*hi*d0, -2*lo*d1), (d0, d1)]
        result = [row["root"]]
        for left, right in pairs:
            assert left <= right
            result.extend((floor(left*SIX), ceil(right*SIX)))
        print("323 bounds in millionths", *result)
        yield result


def controls():
    a, b, l = F(1, 4), F(1), F(-1)
    for m in (F(64), F(-64)):
        for n in map(F, (-3, 0, 3)):
            if m > 0:
                assert a-l*b-(n-l)**2/(4*m) > 0
                contact = l*l/(4*(a-n*n/(4*m)))
                f, g = -l/(2*contact), -n/(2*m)
                lam = F(0)
                assert contact > 0 and b+f+g > 0
                grid = (-1, 0, contact/2, contact, 2*contact)
            else:
                c = a-n*b+m*b*b
                contact = ((l-n)**2+4*m*(b*l-a))/(4*c)
                f = -(l-n+2*m*b)/(2*(contact+m))
                g = -b-f
                lam = l+2*contact*f
                assert contact < 0 and lam > 0 and b+f+g == 0
                grid = (2*contact, contact, contact/2, 0, 1)

            def slope(q):
                return a+l*f+q*f*f+n*g+m*g*g

            assert slope(contact) == 0
            assert l+2*contact*f == n+2*m*g == lam
            for x, y in ((1, 0), (0, 1)):
                da, db = l*x+n*y, x+y
                dl, dn = 2*contact*x, 2*m*y
                assert da+f*dl+g*dn-lam*db == 0
            assert slope(contact-F(1, 100)) < 0 < slope(contact+F(1, 100))
            for q in grid:
                if m > 0:
                    rule = "all" if q <= 0 else "at_least_minus_one" if q <= contact else "three"
                else:
                    rule = "negative" if q < contact else "all"
                yield m, n, q, contact, slope(q), rule


def save(name, header, rows):
    with (BASE / name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    table = list(thresholds())
    cases = list(controls())
    save("thresholds.csv", "root W_low W_high p0_low p0_high p1_low p1_high "
         "shift0_low shift0_high shift1_low shift1_high", table)
    save("regimes.csv", "M N q threshold slope rule", cases)
    print("323 saved", len(table), "root enclosures and", len(cases), "contact controls.")
