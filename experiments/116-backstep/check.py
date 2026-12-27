"""Check 116 independently by integer wave identities and midpoint energies."""
from collections import Counter
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
L = 256
DELTA = Q("0.000001")
UNIT = 10**8


def records(name):
    with (HERE/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def bounds(x):
    base = 10**16
    a, b = x.numerator, x.denominator
    p = isqrt(a*b*base**2)//b
    return Q(p, base), Q(p+(p*p*b != a*base**2), base)


def hi(x):
    return bounds(x)[1]


@lru_cache(None)
def threshold(turns):
    nu2 = (Q(3141592653589793, 10**15)*max(0, 2*turns-1)/L)**2
    q = 1-nu2
    rr = 2*nu2
    assert rr < q
    left, step = rr, q-rr
    for _ in range(40):
        step /= 2
        t = left+step
        s = t-rr
        A = L*(1-t)**2/4
        B = L*nu2*(2-nu2)/4+bounds(s*2)[0]*(q*(t+rr)/t-s/3)
        if B <= A:
            left = t
    return q, bounds(rr), t, min(A, B)


def ceiling(E):
    # Expand the cubic comparison and search on the integer grid.
    low = hi(1+2*hi(E/L))
    target = low**3-3*low+3*E/bounds(2)[0]
    i = int(1000*low)+1
    j = i+1
    while j**3-3*10**6*j <= 10**9*target:
        j *= 2
    while i < j:
        k = (i+j)//2
        if k**3-3*10**6*k > 10**9*target:
            j = k
        else:
            i = k+1
    return Q(i, 1000)


def decisions(row, h, d, energy, winding, minimum, later, margins=True):
    """Rebuild both tests using an independently computed energy and chord."""
    assert d > 0 and h > 0 and d <= 25 and energy > 0
    J = Q("1.04")*energy
    a = 1-d**2*(1/h**2+Q(1, 2))
    assert a > 0
    jump2 = 2*J*d**2/(a*h)
    half = hi(jump2)/2
    q0 = hi(J/h)
    factor = 1+h**2/6
    E = max(J*factor, h*jump2*(16*q0+jump2)/64)
    S = min(ceiling(E), hi(1+2*q0+jump2/4))
    M2 = (S+half)**2
    lam = 4*a+3*d**2*(1-M2)
    # Rewrite 1.04 eta > xi after multiplying both sides by 50 a.
    ok = lam > 0 and lam*lam > 200*d*S*half and 2*a > d*d*(26*M2-1)
    assert ok == bool(int(row["induct"]))
    inside = later <= J
    assert int(row["inside_budget"]) == inside
    assert not ok or inside
    q, (r0, r), t, price = threshold(abs(winding) if winding is not None else 0)
    star = max(r, half)
    full = (1+(M2-1)*d*d/2)*J/a
    mid = E+h*jump2/8+hi(2)*q*(star-r0)
    ok = ok and winding is not None
    room = minimum > r+DELTA
    price_ok = full*factor+DELTA < price
    direct = ok and room and price_ok
    midpoint = ok and minimum > star+half+DELTA and mid+DELTA < price and star**2 <= t
    omit_radius = ok and price_ok
    omit_interp = ok and room and full+DELTA < price
    expected = dict(direct=direct, midpoint=midpoint, skip_radius=omit_radius, skip_interp=omit_interp)
    assert all(int(row[k]) == v for k, v in expected.items())
    if margins:
        values = dict(H=energy, max_next_H=later, J=J, B=price, chord=minimum,
                      radius_slack=minimum-r-DELTA, energy_slack=price-full*factor-DELTA,
                      mid_energy_slack=price-mid-DELTA, mid_radius_slack=minimum-star-half-DELTA,
                      no_interp_slack=price-full-DELTA)
        for key, value in values.items():
            assert abs(Q(row[key])-value) <= abs(value)*Q(6, 10**15)
    return direct or midpoint


def ratio(x, y):
    """Nearest integer, including signed half cases."""
    k, r = divmod(x, y)
    return k+int(r*2 > y or (r*2 == y and k % 2))


def circle(i, n):
    quarter, j = divmod(i, n)
    x = ratio((n*n-j*j)*UNIT, n*n+j*j)
    y = ratio(2*j*n*UNIT, n*n+j*j)
    return [(x, y), (-y, x), (-x, -y), (y, -x)][quarter % 4]


def make(case, h, m, e, sign, last):
    n = int(L/h)
    amp = int(e*UNIT)
    assert amp == e*UNIT
    if case == "rotor":
        return [circle(j*m*4, n) for j in range(n)]
    if case == "diameter":
        y = -amp if last else amp
        return [(-UNIT, y), (UNIT, y)]+[circle(2*i, n-1) for i in range(1, n-1)]
    if case == "square":
        points = [(UNIT, 0)]*n
        k = int(2/h)
        for i in range(k):
            p = (ratio(amp*k+(UNIT-amp)*(k-i), k), 0)
            points[i] = points[2*k+4*m-i] = p
        for i in range(4*m+1):
            ax = (1, 0, -1, 0)
            q = 0 if last else i % 4
            points[k+i] = (amp*ax[q], amp*ax[q-1])
        return points
    assert case == "dip"
    k = int(8/h)
    a, b = {4: (7, 10), 8: (21, 25), 16: (11, 12)}[h.denominator]
    v = (b**k+a**k)*UNIT
    w = b**k-a**k
    pts = [(0, 0)]*(2*k+1)
    pts[k] = (0, sign*(-amp if last else amp))
    for i in range(1, k+1):
        x = ratio(v*(b**i-a**i), w*(b**i+a**i))
        pts[k-i], pts[k+i] = (-x, 0), (x, 0)
    return pts+[circle(2*i, n-2*k) for i in range(1, n-2*k)]


def solve(pair, h, d, forward):
    """Compute an increment instead of the next absolute position.

    Use an unreduced denominator, and check the forward equation separately.
    """
    (aa, other), (p, cur) = pair
    i, j = d.numerator, d.denominator
    r, s = h.numerator, h.denominator
    pos = (25*j+i)*j*r*r
    neg = (25*j-i)*j*r*r
    lap, force = 25*i*i*s*s, 25*i*i*r*r
    unknown, known = (pos, neg) if forward else (neg, pos)
    scale = unknown*p**3
    assert p % aa == 0
    z = p//aa
    a = p*p
    out = []
    for t, u in enumerate(cur):
        f = force*(a-u[0]**2-u[1]**2)
        result = []
        for g, x in enumerate(u):
            left = cur[t-1][g]
            right = cur[(t+1) % len(cur)][g]
            y = other[t][g]*z
            spatial = lap*(right+left-2*x)*a+f*x
            delta = known*(x-y)*a+spatial
            new = x*unknown*a+delta
            old, future = (y*unknown*a, new) if forward else (new, y*unknown*a)
            assert pos*future+neg*old == ((pos+neg)*x*a+spatial)*unknown
            result.append(new)
        out.append(tuple(result))
    return scale, out


def energy(before, after, h, d):
    """Use sum/difference gradients and the complex product form of P."""
    (p, b), (q, u) = before, after
    R = max(p, q)
    assert R % p == R % q == 0
    z, w = R//p, R//q
    v2 = pot = gradient = 0
    x, y = b[-1]
    i, j = u[-1]
    prev = (i*w-x*z, j*w-y*z, i*w+x*z, j*w+y*z)
    RR = R*R
    for (s, t), (a, g) in zip(b, u):
        x, y, i, j = s*z, t*z, a*w, g*w
        dx, dy, ax, ay = i-x, j-y, i+x, j+y
        v2 += dx*dx+dy*dy
        gradient += ((ax-prev[2])**2+(ay-prev[3])**2
                     -(dx-prev[0])**2-(dy-prev[1])**2)
        prev = dx, dy, ax, ay
        pot += (RR-x*i-y*j)**2+(x*j-y*i)**2
    return ((1-d*d/2)*h*v2/(2*d*d)+gradient/(8*h)+h*pot/(4*RR))/RR


def geometry(layer):
    """Intersect the positive imaginary ray and project the origin onto edges."""
    scale, u = layer
    winding = 0
    x, y = u[-1]
    closest, divisor = x*x+y*y, 1
    for a, b in u:
        area = x*b-y*a
        if (x >= 0) != (a >= 0) and (x-a)*area > 0:
            winding += 1 if x >= 0 else -1
        v = x*x+y*y
        w = a*a+b*b
        dot = x*a+y*b
        low = min(v, w)
        if dot < low:
            num, den = v*w-dot**2, v+w-2*dot
        else:
            num, den = low, 1
        if num*divisor < closest*den:
            closest, divisor = num, den
        x, y = a, b
    chord = bounds(Q(closest, divisor*scale**2))[0]
    return (winding if closest else None), chord


def cells(a, b):
    for j, x in enumerate(a):
        points = [x, a[j-1], b[j], b[j-1]]
        rejected = set()
        for p in range(4):
            for q in range(p+1):
                if points[p][0]*points[q][0]+points[p][1]*points[q][1] <= 0:
                    rejected.update((p, q))
        if len(rejected) == 4:
            return False
    return True


def catalog():
    grids = {Q(1, i) for i in (4, 8, 16)}
    for h in grids:
        for m in (1, 3, 5):
            yield "rotor", h, h*Q(".4"), m, 0, 0, 3
        for m, e in product((3, 5, 7), (Q(".001"), Q(".01"))):
            yield "square", h, h*Q(".4"), m, e, 0, 1
        for e, c, T, sign in product(map(Q, (".0001", ".025")), map(Q, (".1", ".4")), (1, 3), (1, -1)):
            yield "dip", h, c*h, 0, e, sign, T
    for h, e in product((1, 2, 4, 8), (Q(".001"), Q(".0001"))):
        yield "diameter", Q(h), Q(1, 16), 0, e, 0, 1


def transitions(details):
    runs = records("transitions")
    rows = {(r["case"], Q(r["h"]), Q(r["d"]), int(r["m"]), Q(r["e"]), int(r["sign"]),
             int(r["T"]), int(r["step"])): r for r in runs}
    assert len(runs) == len(rows) == 149
    tally = {}
    closest = []
    for key in sorted(catalog()):
        case, h, d, m, e, sign, T = key
        forced = case != "rotor"
        x, y = (make(case, h, m, e, sign, last) for last in (False, True))
        assert len(x) == len(y) == L/h
        layers = [(UNIT, v) for v in ((y, x) if forced else (x, y))]
        if forced:
            if case == "diameter":
                hit = [0, 1]
            elif case == "dip":
                hit = [int(8/h)]
            else:
                hit = [int(2/h)+2]
            assert all(sum(x[j][a]+y[j][a] for j in hit) == 0 for a in (0, 1))
        for _ in range(T):
            layers.append(solve(layers[-2:], h, d, not forced))
        if forced:
            layers.reverse()
        budgets = [energy(p, q, h, d) for p, q in zip(layers, layers[1:])]
        winds, radii = zip(*(geometry(p) for p in layers[1:]))
        if case == "dip":
            assert winds[-2:] == ((1-sign)//2, (1+sign)//2)
        elif case == "diameter":
            assert winds[-2:] == (0, 1)
        elif case == "square":
            assert winds[-2:] == (m, 0)
        else:
            assert winds == (m,)*(T+1)
        opened = [cells(p[1], q[1]) for p, q in zip(layers[1:], layers[2:])]
        assert all(opened) == (not forced)
        results = tally.setdefault(case, Counter())
        for step in range(T):
            row = rows.pop((*key, step))
            assert row["windings"] == " ".join(map(str, winds[step:]))
            assert int(row["forced_zero"]) == forced
            assert int(row["changed"]) == (len(set(winds[step:])) > 1)
            assert int(row["open_cells"]) == all(opened[step:])
            passed = decisions(row, h, d, budgets[step], winds[step], radii[step],
                               max(budgets[step+1:]))
            assert not (forced and passed)
            results["total"] += 1
            results["either"] += passed
            results["initial"] += passed and step == 0
            for flag in ("direct", "midpoint", "induct", "inside_budget", "skip_radius", "skip_interp"):
                results[flag] += int(row[flag])
            if case == "diameter" and h in (4, 8) and int(row["skip_interp"]):
                results["coarse"] += 1
            if case == "dip" and int(row["induct"]) and Q(row["radius_slack"]) > 0:
                closest.append((Q(row["energy_slack"]), key, step))
    assert not rows
    assert tally["rotor"]["initial"] and tally["diameter"]["coarse"] and tally["square"]["skip_radius"]
    if details:
        print("116 transition counts", tally)
        if closest:
            print("116 best dip energy slack, parameters and step", max(closest))
        else:
            print("116 no dip meets both induction and radius conditions")


def uniform(details):
    expected = set(product((4, 8, 16), (Q(".1"), Q(".4")), map(Q, (".95", ".99", "1.02")), range(-1, 4)))
    increases = []
    for r in records("uniform"):
        h, d, u, k, z = (Q(r[key]) for key in ("h", "d", "u", "k", "z"))
        expected.remove((1/h, d/h, u, k))
        f = 1-u*u
        a = (2-d*d*f)/25
        b = d*d*f*f*u/2
        assert 2*a*z == -k*b
        current = u+d*d*f*u/2
        older = current-(1+d/25)*d*z
        later = current+(1-d/25)*d*z
        assert (1+d/25)*later+(1-d/25)*older == 2*u+d*d*f*u

        def H(v):
            return L*((1-d*d/2)*(u-v)**2/(2*d*d)+(1-u*v)**2/4)

        H0, H1 = H(older), H(later)
        assert H0 == Q(r["H"]) and H1 == Q(r["next_H"])
        assert H1-H0 == Q(r["change"]) == -L*d*z*(a*z+b)
        assert (H1 > H0) == (k == 1) and (H1 == H0) == (k in (0, 2))
        passed = decisions(r, h, d, H0, 0, u, H1, margins=False)
        if H1 > H0 and passed:
            increases.append(H1/H0-1)
    assert not expected and increases
    if details:
        print("116 protected increases", len(increases), "largest relative increase", float(max(increases)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O for verification.")
    transitions("--details" in sys.argv)
    uniform("--details" in sys.argv)
    print("116  Checked 149 spatial checkpoints and 90 uniform steps")
