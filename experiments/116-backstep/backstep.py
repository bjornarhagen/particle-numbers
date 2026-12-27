"""Prescribe a future slip, solve backwards and test the two bounds of 115."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
L = 256
GAMMA = F(2, 25)
EPS = F(1, 10**6)
P = F("3.141592653589793")
SCALE = 10**8
GRID = 10**16
FINE = (F(1, 4), F(1, 8), F(1, 16))
RATIOS = (F(1, 10), F(2, 5))


def root(x, up=True):
    y = F(x)*GRID**2
    r = isqrt(y.numerator//y.denominator)
    return F(r+int(up and r*r < y), GRID)


@lru_cache(None)
def crossing(m):
    """106 lower bound B, admissible radii, Q."""
    nu = max(0, 2*m-1)*P/L
    lo = r2 = 2*nu**2
    hi = q = 1-nu**2
    if hi <= lo:
        return F(0), r2, F(0), q
    price = P*(2*m-1)*nu*q-L*(nu**2/2-3*nu**4/4)
    for _ in range(40):
        t = (lo+hi)/2
        flat = L*(1-t)**2/4
        trip = price+root(2*(t-r2), False)*(q*(1+r2/t)-(t-r2)/3)
        if flat < trip:
            hi = t
        else:
            lo = t
    return min(flat, trip), r2, t, q


def amplitude(energy):
    r = root(1+2*root(energy/L))
    offset = r**3/3-r
    # Binary search the upward .001 grid.
    def high(k):
        x = F(k, 1000)
        return x > r and root(2, False)*(x**3/3-x-offset) > energy

    low, top = 0, 2000
    while not high(top):
        low, top = top, top*2
    while top-low > 1:
        i = (low+top)//2
        if high(i):
            top = i
        else:
            low = i
    return F(top, 1000)


def assess(h, d, H, chord, winding):
    """Every comparison below uses rational numbers, including root bounds."""
    J = F(26, 25)*H
    c2 = (d/h)**2
    a = 1-c2-d*d/2
    assert a > 0 and H > 0 and 0 < d*GAMMA <= 2
    D2 = 2*d*d*J/(a*h)
    D, p = root(D2), root(J/h)
    interp = 1+h*h/6
    E = J*max(interp, d*d*(p/2+D2/32)/a)
    S = min(root(1+2*p+D2/4), amplitude(E))
    M = S+D/2
    lam = 4*(1-c2)+d*d*(1-3*M*M)
    eta = 1-d*d*(M*M-1)/(2*a)
    xi = 1+d*d/(2*a)
    induct = lam > 0 and GAMMA*lam**2 > 8*d*S*D and eta > 0 and 26*eta > 25*xi

    B, r2, t, q = crossing(abs(winding) if winding is not None else 0)
    r = root(r2)
    star = max(r, D/2)
    direct = (1+(c2+d*d*M*M/2)/a)*J
    mid = E+d*d*J/(4*a)+root(2)*q*(star-root(r2, False))
    valid = induct and winding is not None and B > 0
    rad = chord-r-EPS
    gap = B-interp*direct-EPS
    rad_mid = chord-star-D/2-EPS
    gap_mid = B-mid-EPS
    flags = dict(induct=induct, direct=valid and rad > 0 and gap > 0,
                 midpoint=valid and star**2 <= t and rad_mid > 0 and gap_mid > 0,
                 skip_radius=valid and gap > 0,
                 skip_interp=valid and rad > 0 and B-direct > EPS)
    numbers = dict(J=J, B=B, chord=chord, radius_slack=rad, energy_slack=gap,
                   mid_radius_slack=rad_mid, mid_energy_slack=gap_mid,
                   no_interp_slack=B-direct-EPS)
    return {key: int(v) for key, v in flags.items()}, numbers


# A layer stores a single denominator and an array of integer pairs.
def arc(x):
    quarter = int(x)
    t = x-quarter
    p, q = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    for _ in range(quarter % 4):
        p, q = -q, p
    return p, q


def rounded(points):
    return SCALE, [(round(SCALE*x), round(SCALE*y)) for x, y in points]


def advance(other, current, h, d, direction):
    """A single update, changing the sign of damping for inverse steps."""
    T, b = other
    S, u = current
    assert S % T == 0 and len(b) == len(u)
    z = direction*GAMMA*d/2
    c = (d/h)**2
    coeff = [(2-2*c)/(1+z), c/(1+z), d*d/(1+z), (1-z)/(1+z)]
    E = lcm(*(a.denominator for a in coeff))
    A, B, C, D = (int(E*a) for a in coeff)
    A, B, D = A*S*S, B*S*S, D*S*S*(S//T)
    v = []
    for i, (x, y) in enumerate(u):
        l, k = u[i-1]
        r, s = u[(i+1) % len(u)]
        p, q = b[i]
        w = A+C*(S*S-x*x-y*y)
        v.append((w*x+B*(l+r)-D*p, w*y+B*(k+s)-D*q))
    return E*S**3, v


def ledger(b, u, h, d):
    P, older = b
    Q, newer = u
    K = G = V = 0
    for i, ((x, y), (r, s)) in enumerate(zip(older, newer)):
        K += (r*P-x*Q)**2+(s*P-y*Q)**2
        a, z = older[i-1]
        t, w = newer[i-1]
        G += (x-a)*(r-t)+(y-z)*(s-w)
        V += (P*P-x*x-y*y)*(Q*Q-r*r-s*s)
    return h*K/(2*d*d*(P*Q)**2)+G/(2*h*P*Q)+h*V/(4*(P*Q)**2)


def polygon(layer):
    """Signed crossings of the positive real ray and minimum over all chords."""
    S, points = layer
    m = 0
    num, den = points[0][0]**2+points[0][1]**2, 1
    for i, (x, y) in enumerate(points):
        a, b = points[(i+1) % len(points)]
        area = x*b-y*a
        m += int(y <= 0 < b and area > 0)-int(b <= 0 < y and area < 0)
        dx, dy = a-x, b-y
        length = dx*dx+dy*dy
        if -length < x*dx+y*dy < 0:
            p, q = area*area, length
        else:
            p, q = x*x+y*y, 1
        if p*den < q*num:
            num, den = p, q
    return (m if num else None), root(F(num, den*S*S), False)


def open_cells(left, right):
    # Positive common denominators do not affect signs of dot products.
    a, b = left[1], right[1]
    for i in range(len(a)):
        cell = (a[i-1], a[i], b[i-1], b[i])
        if not any(all(x*p+y*q > 0 for x, y in cell) for p, q in cell):
            return False
    return True


def families():
    for h, m, e in product(FINE, (3, 5, 7), (F(1, 1000), F(1, 100))):
        yield "square", h, h*RATIOS[1], m, e, 0, 1
    for h, e in product(map(F, (1, 2, 4, 8)), (F(1, 1000), F(1, 10000))):
        yield "diameter", h, F(1, 16), 0, e, 0, 1
    for h, c, e, sign, T in product(FINE, RATIOS, (F(1, 10000), F(1, 40)), (-1, 1), (1, 3)):
        yield "dip", h, h*c, 0, e, sign, T
    for h, m in product(FINE, (1, 3, 5)):
        yield "rotor", h, h*RATIOS[1], m, 0, 0, 3


@lru_cache(None)
def bend(n, remaining):
    return [arc(F(2*i, n-remaining)) for i in range(1, n-remaining)]


def prescribed(case, h, m, e, sign):
    n = int(L/h)
    if case == "rotor":
        u = rounded(arc(F(4*m*j, n)) for j in range(n))
        return [u, u]
    if case == "square":
        k = int(2/h)
        ramp = [(1-(1-e)*i/k, 0) for i in range(k)]
        end = ramp[::-1]+[(1, 0)]*(n-2*k-4*m-1)
        loop = [(e, 0), (0, e), (-e, 0), (0, -e)]*m+[(e, 0)]
        return [rounded(ramp+middle+end) for middle in (loop, [(e, 0)]*len(loop))]
    if case == "diameter":
        return [rounded([(-1, y), (1, y)]+bend(n, 1)) for y in (e, -e)]
    assert case == "dip"
    k = int(8/h)
    b = (F(7, 10), F(21, 25), F(11, 12))[FINE.index(h)]
    line = [(1-b**i)/(1+b**i) for i in range(1, k+1)]
    rise = [(x/line[-1], 0) for x in line]
    down = [(-x, 0) for x, _ in reversed(rise)]
    return [rounded(down+[(0, y)]+rise+bend(n, 2*k)) for y in (sign*e, -sign*e)]


def transition_rows():
    for case, h, d, m, e, sign, T in families():
        layers = prescribed(case, h, m, e, sign)
        forward = case == "rotor"
        if not forward:
            layers.reverse()
        for _ in range(T):
            layers.append(advance(layers[-2], layers[-1], h, d, 1 if forward else -1))
        if not forward:
            layers.reverse()
        H = [ledger(b, u, h, d) for b, u in zip(layers, layers[1:])]
        states = [polygon(u) for u in layers[1:]]
        cells = [open_cells(layers[j], layers[j+1]) for j in range(1, T+1)]
        for i, (w, chord) in enumerate(states[:-1]):
            flags, numbers = assess(h, d, H[i], chord, w)
            path = [x for x, _ in states[i:]]
            row = dict(case=case, h=h, d=d, m=m, e=e, sign=sign, T=T, step=i,
                       windings=" ".join(map(str, path)), forced_zero=int(not forward),
                       changed=int(any(x != w for x in path)), open_cells=int(all(cells[i:])),
                       inside_budget=int(max(H[i+1:]) <= numbers["J"]))
            numbers.update(H=H[i], max_next_H=max(H[i+1:]))
            yield row | flags | {key: format(float(v), ".15g") for key, v in numbers.items()}


def uniform_rows():
    for h, c, u, k in product(FINE, RATIOS, map(F, (".95", ".99", "1.02")), range(-1, 4)):
        d, f = h*c, 1-u*u
        z = -k*d*d*f*f*u/(4*GAMMA*(1-d*d*f/2))
        half = d*(f*u-GAMMA*z)/2
        b, v = u-d*(z-half), u+d*(z+half)
        H = L*((z-half)**2/2+(1-u*u)*(1-b*b)/4)
        later = L*((z+half)**2/2+(1-u*u)*(1-v*v)/4)
        flags, numbers = assess(h, d, H, u, 0)
        yield dict(h=h, d=d, u=u, k=k, z=z, H=H, next_H=later, change=later-H,
                   inside_budget=int(later <= numbers["J"])) | flags


if __name__ == "__main__":
    for name, gen in (("transitions", transition_rows), ("uniform", uniform_rows)):
        rows = list(gen())
        with (HERE/(name+".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print("116", name, len(rows))
