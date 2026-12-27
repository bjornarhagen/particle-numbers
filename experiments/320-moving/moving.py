"""Enclose the incoming integrals by Simpson quadrature on the saved polynomials."""
import csv
from fractions import Fraction as F
from math import ceil, comb, factorial, floor
from pathlib import Path

BASE = Path(__file__).resolve().parent
Q = 1 << 80
SPAN = 16**16
UNIT = Q*SPAN
TIME = 48*16
WEIGHTS = [1, 4, 2, 4, 2, 4, 2, 4, 2, 4, 2, 4, 2, 4, 2, 4, 1]
BASIS = [[v**p*16**(16-p) for p in range(17)] for v in range(17)]
BILLION = 10**9
MILLION = 10**6


def entries(alias, study, stem):
    path = BASE/(alias+".csv")
    if not path.is_file():
        path = BASE.parent/study/(stem+".csv")
    csv.field_size_limit(1_000_000)
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def trajectory():
    for tag, study, stem, h, start, count in (
        ("steps156", "156-persist", "steps", 16, 0, 208),
        ("propagation", "168-scale", "propagation", 16, 208, 112),
        ("steps316", "316-boundary", "steps", 8, 160, 416),
    ):
        k = 8*h
        for row in entries(tag, study, stem):
            if row.get("id", "2") != "2":
                continue
            step = int(row["step"])-1
            if h == 8:
                step += 160
            assert start <= step < start+count
            coeff = list(map(int, row["coefficients"].split()))
            assert len(coeff) == (17 if h == 16 else 13)*(2*k+1)
            yield h, step, coeff, int(row.get("E128", "0"))


def phase(a, b, d):
    """Rounded exp((a+ib)/d), using all terms through degree 40."""
    x, y = 1, 0
    den = factorial(40)*d**40
    re = im = 0
    for k in range(41):
        factor = den//(factorial(k)*d**k)
        re += x*factor
        im += y*factor
        x, y = a*x-b*y, a*y+b*x
    return re*Q//den, im*Q//den


def advance(z, base):
    x, y = z
    a, b = base
    return (a*x-b*y)//Q, (a*y+b*x)//Q


def circle(c):
    base = phase(0, c.numerator, c.denominator)
    angles = {0: (Q, 0)}
    for i in range(1, 129):
        x, y = angles[i] = advance(angles[i-1], base)
        angles[-i] = (x, -y)
    return angles


def moments(h):
    # Common denominator (4 H)^4 for all derivative factors.
    result = {}
    den = 4*h
    for n in range(8*h+1):
        result[n] = []
        for p in range(17 if h == 16 else 13):
            def derivative(m):
                return sum(comb(m, i)*factorial(p)//factorial(p-i)
                           *(n+1)**(m-i)*den**(4-m+i)
                           for i in range(min(p, m)+1))
            result[n].append(tuple(derivative(m) for m in range(5)))
    return result


def step_bounds(total, raw, angular, h):
    m0, m1, m2, m3, m4 = [F(x, Q*(4*h)**4) for x in raw]
    assert m0 < 100
    total[0] += m4/(180*h*16**4)
    total[1] += (m0*m4+4*m1*m3+3*m2*m2)/(180*h*16**4)
    total[2] += m0/h
    total[3] += m0*F(angular, Q*h)


def integrate(centers=None):
    """Without centers assemble the Fourier sum for J. Otherwise integrate Re W Im W."""
    weighted = centers is None
    if weighted:
        numerator = {n: (0, 0) for n in range(-128, 129)}
        bounds = [F(0)]*4
    else:
        angles = [circle(z) for z in centers]
        products = [0, 0]
    current, clock, peak = None, 0, 0
    for h, step, coeff, err in trajectory():
        peak = max(peak, err)
        assert F(step, h) == clock
        clock += F(1, h)
        if h != current:
            current = h
            limit = 8*h
            stride = 2*limit+1
            modes = range(-limit, limit+1)
            bases = {n: phase(-int(weighted), -n, 64*h) for n in modes}
            pos = {n: (Q, 0) for n in modes}
            for n in modes:
                for _ in range(16*step):
                    pos[n] = advance(pos[n], bases[n])
            if weighted:
                factors = moments(h)
        if weighted:
            raw = [0]*5
            angular = 0
        else:
            fields = [[[0, 0] for _ in WEIGHTS] for _ in angles]
        for k, n in enumerate(modes):
            polynomial = coeff[k::stride]
            if weighted:
                for a, factors_p in zip(polynomial, factors[abs(n)]):
                    size = abs(a)
                    angular += size*abs(n)
                    for m, factor in enumerate(factors_p):
                        raw[m] += size*factor
                u, v = numerator[n]
            x, y = pos[n]
            base = bases[n]
            for node, weight in enumerate(WEIGHTS):
                if node:
                    x, y = advance((x, y), base)
                value = sum(a*t for a, t in zip(polynomial, BASIS[node]))
                if weighted:
                    scale = value*weight*(16//h)
                    u += x*scale
                    v += y*scale
                else:
                    for field, angle in zip(fields, angles):
                        a, b = angle[n]
                        field[node][0] += value*(a*x-b*y)
                        field[node][1] += value*(a*y+b*x)
            pos[n] = x, y
            if weighted:
                numerator[n] = u, v
        if weighted:
            step_bounds(bounds, raw, angular, h)
        else:
            for i, field in enumerate(fields):
                products[i] += sum(w*x*y for w, (x, y) in zip(WEIGHTS, field))*(16//h)
    assert clock == 72
    if weighted:
        return numerator, bounds, 12*F(33*peak, 32*2**128)
    return [F(v, TIME*(UNIT*Q**2)**2) for v in products]


def find_center(coef, start, end, falling):
    def value(point):
        angles = circle(point)
        return F(sum(a*angles[n][0]-b*angles[n][1] for n, (a, b) in coef.items()),
                 TIME*UNIT*Q**2)
    lo, hi = F(start, 256), F(end, 256)
    for _ in range(20):
        mid = (lo+hi)/2
        if (value(mid) >= 0) == falling:
            lo = mid
        else:
            hi = mid
    c = (lo+hi)/2
    return c, value(c)


def cosine(c):
    x, y = circle(c)[2]
    base = phase(0, -36, 16)
    z = Q, 0
    for _ in range(16):
        z = advance(z, base)
    return F(x*z[0]-y*z[1], Q**2)



def window(l, u):
    if u < 0:
        h, side = F(1, 2), "above"
    elif l > F(1, 2):
        h, side = (1-F(1, 2)/l)/2, "above"
    elif 0 < l and u < F(1, 2):
        h, side = min(F(1), F(1, 2)/u-1)/2, "below"
    else:
        return "unresolved", "", "", ""
    far = max(abs(l), abs(u))
    assert (2+2*far)*F(96, 100) > F(1, 4)+far
    gap = 3*h*h*min(l*l, u*u)/4
    return side, h, gap, gap*8/30


def controls():
    arcs = list(entries("arcs312", "312-regions", "arcs"))
    assert len(arcs) == 5
    assert all(F(int(r["B2"]), MILLION)+F(5, 4)+F(2, BILLION) < 30 for r in arcs)
    assert all(int(r["margin"]) > 0 for r in arcs)
    for row, start, end, quantity in ((arcs[1], 342, 356, "-J'"), (arcs[3], 632, 650, "J'")):
        assert (int(row["start"]), int(row["end"]), row["quantity"]) == (start, end, quantity)
        assert int(row["margin"]) > 470000
    last = list(entries("capture316", "316-boundary", "capture"))[-1]
    assert int(last["time"]) == 72 and int(last["C_upper"]) < 0
    small = F(int(last["H12"]), 10**12)
    assert 120*small*(1+6*small) < F(".0011")
    assert sum(F(18**i, factorial(i)) for i in range(51)) > 60000000
    assert F(21*3**41, factorial(41)) < F(1, 2**85)
    assert F(1, 32)+F(3, 2) < 2
    assert 9216*2**63 < 2**77
    assert F(72*101**2+1, 2**61) < F(1, BILLION)
    assert F(".96")**2 < F(15, 16)
    for p in range(4):
        assert F(sum(w*v**p for v, w in enumerate(WEIGHTS)), 48*16**p) == F(1, p+1)
    assert (F(2, 3)-F(2, 5))/24 == F(1, 90)
    for L, side in ((F(-1), "above"), (F(1, 4), "below"), (F(1), "above")):
        predicted, h, gap, time_factor = window(L, L)
        assert predicted == side and gap > 0 and time_factor > 0
        for z in (h/2, h):
            for s in (-1, 1):
                f = -1/(2*L*(1+s*z))  # displacement in units of rho
                assert F(1, 4)+L*f+(1-z*z)*L**2*f**2 == 0
                assert (1+f)*(1 if side == "above" else -1) > 0
        assert F(1, 4)-L**2/(4*2*L**2) == F(1, 8)
    for count in range(1, 5):
        for orientation in (-1, 1):
            x = -orientation
            winding = 0
            for _ in range(count):
                for height in (-1, 1):
                    dx = -height*2*orientation
                    if height < 0 and x*(x+dx) < 0:
                        winding += 1 if dx > 0 else -1
                    x += dx
            assert x == -orientation and winding == count*orientation


def save(name, header, records):
    with (BASE/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def main():
    controls()
    print("320 forming the frequency sum", flush=True)
    coef, (ej, ei, mass, angular), delta = integrate()
    error = ej+4*delta+F(72, 10*60000000)+F(1, BILLION)
    candidates = [find_center(coef, 342, 356, True), find_center(coef, 632, 650, False)]
    print("320 integrating the product at both angles", flush=True)
    products = integrate([c for c, _ in candidates])
    rows, windows, limits = [], [], []
    for tag, (c, value), product in zip("ab", candidates, products):
        radius = ceil((abs(value)+error)*BILLION/F(".47"))
        dc = F(radius, BILLION)
        limits.append((c-dc, c+dc))
        center = -product-F(15, 16)*(1+cosine(c))
        pad = ei+(mass+72*delta)*delta+dc*(2+angular)+F(".0011")+F(1, BILLION)
        lower = floor((center-pad)*MILLION)
        upper = ceil((center+pad)*MILLION)
        rows.append([tag, c, radius, floor(value*BILLION), ceil(error*BILLION), lower, upper])
        windows.append([tag, *window(F(lower, MILLION), F(upper, MILLION))])
        print("320 enclosed", *rows[-1], "case", windows[-1][1])
    save("roots.csv", "root center radius9 value9 error9 lower6 upper6", rows)
    save("windows.csv", "root case h q_gap time_factor", windows)
    (a0, a1), (b0, b1) = limits
    inside, unresolved = [], []
    for i in range(1, 403):
        x = F(i, 128)
        if a1 < x < b0:
            inside.append(i)
        elif a0 <= x <= b1:
            unresolved.append(i)
    print("320 opposite pairs", len(inside), "unresolved", unresolved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
