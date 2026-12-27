"""Certify the first zero of 156 from its exact trajectory. Use python run.py 183."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
K, P, RATE, SCALE = 128, 16, 16, 1 << 80
B = F(26, 10**15)
E0, E1, E2 = 5*B, F(1, 10**10), F(2, 10**7)
TIMES = F("4.8707084490"), F("4.8707084492")


def save(name, header, data):
    with (HERE/(name+".csv")).open("w", newline="") as out:
        stream = csv.writer(out, lineterminator="\n")
        stream.writerow(header.split())
        stream.writerows(data)


def source(name):
    path = HERE/(name+".csv")
    if not path.exists():
        path = HERE.parent/"156-persist"/path.name
    with path.open(newline="") as f:
        for x in csv.DictReader(f):
            if x["id"] == "2":
                yield x


def blocks():
    csv.field_size_limit(1 << 21)
    exact, = [a for a in source("attempts") if a["input"] == "exact"]
    assert [exact[k] for k in "K degree rate bits step status".split()] == [
        "128", "16", "16", "80", "208", "permanent"]
    for i, row in enumerate(source("steps"), 1):
        assert int(row["step"]) == i
        vals = list(map(int, row["coefficients"].split()))
        assert len(vals) == (P+1)*(2*K+1)
        a = [vals[j:j+2*K+1] for j in range(0, len(vals), 2*K+1)]
        yield row, a
    assert i == 208 and row["Y128"] == exact["Y128"]


def bounds(rows):
    integral = F(sum(int(r["integral"]) for r in rows),
                 16*SCALE**3*RATE*lcm(*range(1, 3*P+2)))
    D = 4*149*E0+28*B
    second = 4*(149*E1+42*4000*E0)+96*28*B
    tests = [
        ("Y", F(max(int(r["Y128"]) for r in rows), 1 << 128), B),
        ("integral", integral, B),
        ("radius", F(max(int(r["upper"]) for r in rows), SCALE**2), 36),
        ("u", 6+E0, 7),
        ("modes", 6*K+1, 28**2),
        ("slope", (K//4)**2*(2*K+1)*36, 4000**2),
        ("lip", F(1, 16)+3*49, 149),
        ("first", D+E0/4, E1),
        ("second", second, E2),
    ]
    return [(label, a, b, int(a < b)) for label, a, b in tests]


def moments(a):
    # Supremum derivative estimates for SCALE*w on its full step.
    out = {}
    for p in range(3):
        for q in range(3):
            out[p, q] = sum(
                abs(c)*factorial(j)//factorial(j-p)*abs(l)**q
                for j, row in enumerate(a) if j >= p for l, c in enumerate(row, -K))
    return out


def axis(a, p, q, s, opposite=False):
    # Normalize for derivatives in s and theta. Take i**q outside the sum.
    coeffs = []
    for j in range(p, P+1):
        val = sum(c*l**q*(-1 if opposite and l % 2 else 1) for l, c in enumerate(a[j], -K))
        coeffs.append(val*factorial(j)//factorial(j-p))
    z = 0
    for value in reversed(coeffs):
        z = z*s+value
    return F(z, SCALE)


def nodes(a, norms):
    start, stop = (RATE*t-77 for t in TIMES)
    assert 0 < start < stop < 1
    m = {index: F(v, SCALE) for index, v in norms.items()}

    def enclose(p, q, factor, error, opposite=False):
        center = factor*axis(a, p, q, start, opposite)
        change = abs(factor)*m[p+1, q]*(stop-start)+error
        return center-change, center+change

    v = enclose(1, 0, RATE, E1)
    slope = enclose(0, 1, F(1, 4), E1)
    curve = enclose(0, 2, F(-1, 16), E2)
    drag = -v[1]/2, -v[0]/2
    accel = curve[0]+drag[0], curve[1]+drag[1]
    products = [x*y for x in v for y in slope]
    tests = [
        ("strip_time_max", RATE*(axis(a, 1, 0, 0)+m[2, 0])+E1, None, 0),
        ("strip_angle_min", axis(a, 0, 1, 0)-m[1, 1]-m[0, 2]/128-4*E1, 0, None),
        ("start_min", axis(a, 0, 0, start)-E0, 0, None),
        ("end_max", axis(a, 0, 0, stop)+E0, None, 0),
        ("opposite", enclose(0, 0, 1, E0, True), F(".93"), None),
        ("velocity", v, F("-.378"), F("-.377")),
        ("slope", slope, F(".120"), F(".121")),
        ("curvature", curve, F("-.544"), F("-.543")),
        ("drag", drag, 0, None),
        ("acceleration", accel, None, 0),
        ("jacobian", (min(products), max(products)), None, 0),
    ]
    for name, value, lo, hi in tests:
        x, y = value if isinstance(value, tuple) else (value, value)
        ok = (lo is None or lo < x) and (hi is None or y < hi)
        yield name, x, y, int(ok)


def multiply(a, b):
    out = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if i+j+k+l <= 10:
                key = (i+k, j+l)
                out[key] = out.get(key, 0)+x*y
    return {k: v for k, v in out.items() if v}


def jets(shift, sign, cubic):
    a = {(0, 0): F(1)}
    # sign=−1 gives the x↦4π−x reflection, sign=0 the separate rest control.
    b = {(1, i): (-1)**((i-1)//2)*(2*(-1)**shift*F(1, 4**i)+F(sign, 2**i))/factorial(i)
         for i in range(1, 10, 2) if sign}
    for t in range(9):
        squared = multiply(a, a)
        for key, value in multiply(b, b).items():
            squared[key] = squared.get(key, 0)+value
        for z in (a, b):
            product = multiply(squared, z) if cubic else {}
            for j in range(9-t):
                f = z.get((t, j), 0)-product.get((t, j), 0)
                term = (j+2)*(j+1)*z.get((t, j+2), 0)
                next_term = f+term-F(t+1, 2)*z.get((t+1, j), 0)
                if next_term:
                    z[t+2, j] = next_term/((t+1)*(t+2))
    return [a.get((j, 0), 0) for j in range(11)]


def mechanism():
    for name, sign, cubic in (("original", 1, True), ("reflected", -1, True), ("linear", 1, False)):
        for axis in (0, 1):
            v = jets(axis, sign, cubic)
            base = jets(axis, 0, cubic)
            yield name, axis, *(x-y for x, y in zip(v, base, strict=True))


@lru_cache(maxsize=1024)
def direction(i, depth, reflected):
    # Exact e^(i*l*theta) on a dyadic midpoint of the rational chart.
    y, v = 2*i+1, 2 << depth
    a, b, c = v*v-y*y, 2*v*y, v*v+y*y
    if reflected:
        a = -a
    den = c**K
    cosines, sines = [], []
    x, z, factor = 1, 0, den
    for _ in range(K+1):
        cosines.append(x*factor)
        sines.append(z*factor)
        x, z = x*a-z*b, z*a+x*b
        factor //= c
    return cosines, sines, den


def exclude(i, a, norms, reflected):
    # A rectangle index p at depth r means [p/2^r,(p+1)/2^r].
    @lru_cache(maxsize=128)
    def time(p, r):
        s, d = 2*p+1, 2 << r
        powers = [s**j*d**(P-j) for j in range(P+1)]
        c = [sum(w*x for w, x in zip(powers, col, strict=True)) for col in zip(*a)]
        return ([c[K]]+[c[K+j]+c[K-j] for j in range(1, K+1)],
                [0]+[c[K+j]-c[K-j] for j in range(1, K+1)], d**P)

    starts = [(0, 0, 0, 0)]
    if i == 78 and not reflected:
        starts = [(0, 0, 1, j) for j in range(1, 9)]
    pile = [(s, p, y, q, q) for s, p, y, q in starts]
    checked = excluded = unresolved = max_s = max_y = 0
    minimum = None
    while pile:
        t, p, y, q, base = pile.pop()
        checked += 1
        max_s, max_y = max(max_s, p), max(max_y, q)
        re, im, dt = time(t, p)
        cs, sn, dy = direction(y, q, reflected)
        den = dt*dy
        value = max(abs(sum(c*x for c, x in zip(re, cs, strict=True))),
                    abs(sum(c*x for c, x in zip(im, sn, strict=True))))
        # Contributions M10/(2*2^p), M01/2^q with shared dyadic denominator.
        time_cost = norms[1, 0] << q
        angle_cost = norms[0, 1] << (p+1)
        shared = 1 << (p+q+1)
        margin = ((value*shared-den*(time_cost+angle_cost))*E0.denominator
                  -SCALE*E0.numerator*den*shared)
        if margin > 0:
            excluded += 1
            below = margin//(den*shared*E0.denominator)
            minimum = below if minimum is None else min(minimum, below)
        elif p == 20 and q == base+20:
            unresolved += 1
        elif p < 20 and (time_cost >= angle_cost or q == base+20):
            pile.extend((2*t+b, p+1, y, q, base) for b in (0, 1))
        else:
            pile.extend((t, p, 2*y+b, q+1, base) for b in (0, 1))
    time.cache_clear()
    return i, reflected, len(starts), checked, excluded, unresolved, max_s, max_y, minimum


def run():
    rows, tests = [], []
    for row, a in blocks():
        i = int(row["step"])
        rows.append(row)
        m = moments(a)
        if i == 78:
            save("nodes", "test lower upper passed", nodes(a, m))
        for chart in (0, 1):
            tests.append(exclude(i, a, m, chart))
        if i % 16 == 0:
            print("183 exclusion through step", i, flush=True)
    save("boxes", "step chart initial tested excluded unresolved time_depth angle_depth margin80", tests)
    save("bounds", "test value ceiling passed", bounds(rows))
    save("mechanism", "launch axis "+" ".join(f"t{j}" for j in range(11)), mechanism())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
