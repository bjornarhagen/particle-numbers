"""Angular selection, exact aliases and change of winding. Use python run.py 143."""
from cmath import exp, phase
from fractions import Fraction as F
from functools import lru_cache
from math import cos, gcd, pi
from pathlib import Path
import csv


HERE = Path(__file__).resolve().parent


def save(label, fields, rows):
    with (HERE/(label+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def times(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


@lru_cache(None)
def legendre(l):
    if l == 0:
        return [1]
    if l == 1:
        return [0, 1]
    return [F((2*l-1)*x-(l-1)*y, l)
            for x, y in zip([0]+legendre(l-1), legendre(l-2)+[0, 0])]


def differentiated(l, m):
    p = legendre(l)
    for _ in range(abs(m)):
        p = [k*p[k] for k in range(1, len(p))]
    return p


@lru_cache(None)
def integral(l, m, ll, mm):
    if abs(m-mm) > 1:
        return F(0)
    p = times(differentiated(l, m), differentiated(ll, mm))
    if m == mm:
        p = [0]+p
    for _ in range((abs(m)+abs(mm)+abs(m-mm))//2):
        p = times(p, [1, 0, -1])
    return sum(F(2*p[k], k+1) for k in range(0, len(p), 2))


def states(n):
    for l in range(n):
        for m in range(-l, l+1):
            yield l, m


def atomic():
    for n in range(2, 10):
        for nf in range(1, min(3, n)):
            for l, m in states(n):
                for ll, mm in states(nf):
                    d = (mm-m) % 27
                    yield (n, l, m, nf, ll, mm, integral(l, m, ll, mm),
                           int(d in (1, 26)), int(d in (0, 1, 26)), int(d in (2, 25)))


def product(p, q):
    n = len(p)
    z = [0]*n
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                if y:
                    z[(i+j) % n] += x*y
    return z


def cubic(p):
    return product(product(p, [p[0]]+p[:0:-1]), p)


def read_mode(field, scale):
    n = len(field)
    total = [0]*n
    for j, p in enumerate(field):
        for k, v in enumerate(p):
            total[(k-j) % n] += v
    # Divide by the monic polynomial 1 + Z^(N/3) + Z^(2N/3).
    for k in range(n-1, 2*n//3-1, -1):
        v = total.pop()
        total[k-n//3] -= v
        total[k-2*n//3] -= v
    den = n*scale
    g = gcd(den, *total)
    return den//g, " ".join(str(v//g) for v in total)


def run_modes(n, b, nonlinear, steps):
    old = [[1]+[0]*(n-1) for _ in range(n)]
    scale0, scale = 1, b.denominator
    field = [[scale]+[0]*(n-1) for _ in range(n)]
    for j, p in enumerate(field):
        p[2*j % n] += b.numerator
    yield 0, *read_mode(old, scale0)
    for t in range(1, steps+1):
        yield t, *read_mode(field, scale)
        if t == steps:
            break
        weights = scale**2, 15*scale**3//scale0
        nxt = []
        for j, p in enumerate(field):
            c = cubic(p) if nonlinear else [0]*n
            nxt.append([weights[0]*(31*x+left+right)-weights[1]*prev-value
                        for x, left, right, prev, value in zip(
                            p, field[j-1], field[(j+1) % n], old[j], c)])
        old, field = field, nxt
        scale0, scale = scale, 17*scale**3


def modes():
    for power in (2, 3, 4):
        n = 3**power
        for b in (F(1, 2), F(1), F(-1), F(2)):
            for nonlinear in (0, 1):
                for row in run_modes(n, b, nonlinear, power+2):
                    yield n, b, nonlinear, *row


def winding(w):
    minimum = float("inf")
    angle = 0.
    for a, b in zip(w, w[1:]+w[:1]):
        diff = b-a
        x = min(1., max(0., -(a/diff).real)) if diff else 0.
        minimum = min(minimum, abs(a+x*diff))
        angle += phase(b*a.conjugate())
    return ("?" if minimum <= 1e-9 else round(angle/(2*pi))), format(minimum, ".13g")


def rotation(n, q):
    return [exp(1j*(q*2*pi*j/n+.137)) for j in range(n)]


def kicks(n, q, kind):
    d, h = 9/n, 36/n
    g = d/4
    if kind == "rotating":
        v = [3*w for w in rotation(n, q)]
    else:
        v = [3j*cos(q*2*pi*j/n) for j in range(n)]
    old = [1+0j]*n
    u = [1+d*(1-g)*z for z in v]
    yield 0, *winding(old)
    for k in range(1, round(40/d)+1):
        yield k, *winding(u)
        u, old = [((2+d*d*(1-abs(x)**2))*x-(1-g)*old[j]+(d/h)**2*
                   (u[j-1]+u[(j+1) % n]-2*x))/(1+g) for j, x in enumerate(u)], u


def thresholds(n, q):
    first = q*pi/n
    angles = [q*2*pi*(j+.5)/n+.137 for j in range(n//gcd(n, q))]
    offsets = [angle % (2*pi)-pi for angle in angles]
    return sorted(cos(x)/cos(first) for x in offsets if abs(x) < first)


def turns():
    for n in (36, 72):
        for q in (1, 2, 3, 4, 6):
            for mode in (q, -q):
                for kind in ("rotating", "balanced"):
                    for k, w, low in kicks(n, mode, kind):
                        yield kind, n, mode, "", k, w, low
    for n in (35, 36, 37):
        for q in (2, 3, 4, 6):
            limits = thresholds(n, q)
            phase_list = rotation(n, q)
            for b in [1]+[(s+t)/2 for s, t in zip(limits, limits[1:])]+[2]:
                u = [1+b*z for z in phase_list]
                yield "threshold", n, q, b, 1, *winding(u)


if __name__ == "__main__":
    save("angular", "n l m nf lf mf angular plane scalar_and_plane double", atomic())
    save("modes", "n b cubic tick denominator residue", modes())
    save("turns", "kind n q b tick winding minimum", turns())
