"""Verify the two growing states by full residuals, then audit all drift intervals."""
import argparse
import hashlib
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


BASE = Path(__file__).resolve().parent
GRID = 1 << 160
SMALL = Q(1, 1 << 80)
COEFF = 10**24
SCALE = 10**18


def records(path, header, size, digest=None):
    payload = path.read_bytes()
    if digest:
        assert hashlib.sha256(payload).hexdigest() == digest
    lines = payload.decode("ascii").splitlines()
    assert lines[0] == header
    rows = [tuple(map(int, line.split(","))) for line in lines[1:]]
    assert len(rows) == size and all(len(r) == header.count(",")+1 for r in rows)
    rebuilt = [header]+[",".join(map(str, r)) for r in rows]
    assert payload == ("\n".join(rebuilt)+"\n").encode("ascii")
    return rows


def inputs():
    path = BASE/"modes.csv"
    if not path.exists():
        path = BASE.parent/"402-branch"/path.name
    rows = records(path, "m,q,p,v,rate", 449,
                   "454305a7fe121e5e5ae2206deccbe0d4b76c571dc46b70369d182dc35073893c")
    shared = records(BASE/"shared.csv", "m,p_C,v_C,t_C", 449)
    q, c, b = {}, {}, {}
    for j in range(449):
        m, f, y, v, tb = rows[j]
        i, x, w, tc = shared[j]
        assert i == m == j-224
        if j:
            assert not (v or w or tb or tc)
        if m % 2:
            assert not (x or f)
        else:
            assert not y
        for target, value in ((q, f), (c, x), (b, y)):
            if value:
                target[m] = value
    return q, c, b, shared[0][2:], rows[0][3:]


def potential(field, p):
    # Terms joining mode j of p to i=m-n+j and i=m+n-j.
    rho, square, out = {}, {}, {}
    for m, x in field.items():
        for n, y in field.items():
            rho[m-n] = rho.get(m-n, 0)+2*x*y
            square[m+n] = square.get(m+n, 0)+x*y
    for j, a in p.items():
        for shift, coeff in rho.items():
            i = j+shift
            out[i] = out.get(i, 0)+a*coeff
        for shift, coeff in square.items():
            i = shift-j
            out[i] = out.get(i, 0)+a*coeff
    return out


def modes(q, c, b, shared, alt, details, misses):
    u = sum(q.values())**2
    v = sum(x*(-1 if (m//2) % 2 else 1) for m, x in q.items())**2
    for case, field, (y, t), z in (("C", c, shared, v),
                                  ("B", b, alt, 2*GRID**2-u-v)):
        left = u+z+2*GRID*y
        assert 0 < left**2 <= 4*(u*u-u*z+z*z) < (left+2*GRID)**2
        assert (t+GRID//4)**2 <= y*GRID+GRID**2//16 < (t+GRID//4+1)**2
        if not 45*GRID < 100*y < 46*GRID < 100*t < 48*GRID:
            misses.append((case, "rate box"))
        size = sum(map(abs, field.values()))
        if sum(field.values()) != GRID or size > 4*GRID:
            misses.append((case, "size or normalization"))
        if sum(abs(m*x) for m, x in field.items()) > 32*GRID:
            misses.append((case, "slope"))

        image = potential(q, field)
        for m, x in field.items():
            image[m] = image.get(m, 0)+(GRID*(m*m-64)//64+y)*GRID*x
        e = 8*(Q(sum(map(abs, image.values())), GRID**3)+29*SMALL*Q(size, GRID))
        if e*10**19 > 2:
            misses.append((case, "residual"))
        if details:
            print("mode and residual ceiling in 1e-30", case, -((-e*10**30)//1))


def products(q, c, b):
    for p in (c, b):
        yield Q(sum(x*x for x in p.values()), GRID**2)
    for p in (c, b):
        vector = potential(p, q)
        yield -Q(sum(c[i]*vector.get(i, 0) for i in c), GRID**4)


def outward(left, right, low, high, base):
    assert left <= right and low <= high
    assert low*left.denominator <= base*left.numerator < (low+1)*left.denominator
    assert (high-1)*right.denominator < base*right.numerator <= high*right.denominator


def coefficients(values, shared, alt, details, misses):
    rows = records(BASE/"coefficients.csv", "index,low24,high24", 14)
    intervals = []

    def verify(lo, hi):
        index = len(intervals)
        i, a, b = rows[index]
        assert i == index
        outward(lo, hi, a, b, COEFF)
        if b-a >= 10**16:
            misses.append((i, "coefficient width"))
        if details:
            print("coefficient bounds in 1e-24", i, a, b)
        intervals.append((Q(a, COEFF), Q(b, COEFF)))

    for i, x in enumerate(values):
        error = Q(1, 10**16) if i < 2 else Q(12, 10**15)
        verify(x-error, x+error)
    for t in (shared[1], alt[1]):
        verify(Q(t, GRID)-20*SMALL, Q(t, GRID)+20*SMALL)

    def corners(fn, *indices):
        points = product(*(intervals[i] for i in indices))
        samples = [fn(*corner) for corner in points]
        verify(min(samples), max(samples))

    corners(lambda f, s: f-s, 5, 4)
    corners(lambda f, s: f/s, 5, 4)
    corners(lambda i, n, s, u: 2*i/(n*(4*s+1)*u), 2, 0, 4, 4)
    corners(lambda i, n, s, f, u: 2*i/(n*(4*s+1)*(2*f-u)), 3, 0, 4, 5, 4)
    corners(lambda i, n, f, s: 4*i/(n*(4*f+1)*s), 3, 1, 5, 4)
    corners(lambda r, i, j: r*i-j, 7, 8, 10)
    corners(lambda r, i: -r*i, 7, 9)
    corners(lambda h, l: h/l, 12, 11)
    nc, nb, ic, mix, slow, fast, gap = intervals[:7]
    if nc[0] <= 0 or nb[0] <= 0:
        misses.append("norm bounds")
    if max(ic[1], mix[1]) >= 0:
        misses.append("overlap forecasts")
    if not Q(46, 100) < slow[0] <= slow[1] < fast[0] <= fast[1] < Q(48, 100):
        misses.append("growth rates")
    if not gap[0]*10**9 > 172 or not gap[1]*10**9 < 173:
        misses.append("rate gap")
    for i in (11, 12):
        if not Q(1, 100) < intervals[i][0] <= intervals[i][1] < 10:
            misses.append((i, "drift constant"))
    if intervals[13][0] <= 1 or intervals[13][1]*5000 >= 5001:
        misses.append("ratio")
    assert intervals[11][0] > 0 and intervals[13][0] > 0
    return intervals


def exp_grid(x, stored, ceiling):
    assert 0 <= x <= 6
    if x == 0:
        assert stored == SCALE
        return
    term = val = Q(1)
    for n in range(1, 130):
        term *= -x/n
        val += term
        if n >= 65 and n % 2:
            a, b = SCALE*val, SCALE*(val-term)
            if ((stored-1 < a <= b <= stored) if ceiling
                    else (stored <= a <= b < stored+1)):
                return
    raise ArithmeticError("Unverified exponential grid point")


def compare_to_threshold(setting, ratio):
    return SCALE*(SCALE-setting)**2 - setting*setting*ratio


def decision(low, high):
    assert low <= high
    if low > 0:
        return 1
    return -1 if high < 0 else 0


def times(values, details, misses):
    names = "T,qlo18,qhi18,Rlo18,Rhi18,alo18,ahi18,Mlo18,Mhi18,s45,s50,s55"
    rows = records(BASE/"balance.csv", names, 12)
    gap, rho = values[6:8]
    left, right, ratio = values[11:]
    schedule = [0]+[10**i for i in range(7)]+[(10**6)<<k for k in range(1, 5)]
    previous = None
    for j, row in enumerate(rows):
        t, q1, q2, r1, r2, a1, a2, m1, m2, *signs = row
        assert t == schedule[j]
        exp_grid(2*t*gap[1], q1, False)
        exp_grid(2*t*gap[0], q2, True)
        q = (Q(q1, SCALE), Q(q2, SCALE))
        outward(q[0]*ratio[0], q[1]*ratio[1], r1, r2, SCALE)
        assert 0 < r1 <= r2 and 0 < a1 <= a2 < SCALE

        assert compare_to_threshold(a1, r2) >= 0 > compare_to_threshold(a1+1, r2)
        assert compare_to_threshold(a2-1, r1) > 0 >= compare_to_threshold(a2, r1)
        mean = [(h*x-l)/(4+4*r) for h, x, l, r in product(right, q, left, rho)]
        outward(min(mean), max(mean), m1, m2, SCALE)
        for label, lo, hi in (("q", q1, q2), ("R", r1, r2),
                              ("setting", a1, a2), ("shift", m1, m2)):
            if not 0 <= hi-lo < 10**10:
                misses.append((t, label, "width"))
        for i, n in enumerate((9, 10, 11)):
            s = decision(n*SCALE-20*a2, n*SCALE-20*a1)
            assert signs[i] == s
            direct = decision(n*n*r1-(20-n)**2*SCALE, n*n*r2-(20-n)**2*SCALE)
            if s == 0 or s != direct or (n == 10 and s != decision(m1, m2)):
                misses.append((t, n, "sign"))
        if signs[0] != -1 or signs[2] != (1 if j < 8 else -1):
            misses.append((t, "outer settings"))
        if (j == 0 and signs[1] != 1) or (j >= 4 and signs[1] != -1):
            misses.append((t, "equal weights"))
        if previous is not None and previous >= a1:
            misses.append((t, "ordering"))
        previous = a2
        for index, lo, hi in [(0, 499, 500), (7, 540, 550), (11, 930, 950)]:
            if j == index and not lo*10**15 < a1 <= a2 < hi*10**15:
                misses.append((t, "setting forecast"))
        if details:
            print("T and setting bounds in 1e-18, signs", t, a1, a2, *signs)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    misses = []
    q, c, b, shared, alt = inputs()
    modes(q, c, b, shared, alt, details, misses)
    intervals = coefficients(products(q, c, b), shared, alt, details, misses)
    times(intervals, details, misses)
    print("427 verified both modes, 14 coefficient intervals and 12 comparisons")
    print("427 misses", misses)


if __name__ == "__main__":
    main()
