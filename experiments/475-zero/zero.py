"""Verify the zero and one camera collision by polynomial Bernstein bounds."""

import csv
from fractions import Fraction as Q
from math import ceil, comb, floor, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
A, WIDTH = Q(".249"), Q(".0002")
SCALE = 10**12


def add(*terms):
    out = [Q(0)]*max(map(len, terms))
    for polynomial in terms:
        for i, value in enumerate(polynomial):
            out[i] += value
    while len(out) > 1 and not out[-1]:
        out.pop()
    return out


def mul(*items):
    ans = [Q(1)]
    for v in items:
        if isinstance(v, (int, Q)):
            ans = [v*a for a in ans]
            continue
        product = [Q(0)]*(len(v)+len(ans)-1)
        for j, a in enumerate(ans):
            for h, b in enumerate(v):
                product[j+h] += a*b
        ans = product
    return add(ans)


def derivative(x):
    return [j*x[j] for j in range(1, len(x))] or [Q(0)]


def lengths(profile):
    # z=cos(l*theta). Remove a sine from each odd spatial derivative.
    if profile:
        d = mul(Q("-.151"), [0, Q(".98"), 0, Q(".02")])
        w = Q(6, 5)
    else:
        d = mul(A/27, [12, -50, -21, 36, -4])
        w = Q(2, 5)
        assert derivative(d) == mul(A/27, [-1, 1], [Q(1, 2), 1], [100, -16])
    sin2 = [1, 0, -1]
    u = mul(-w, derivative(d))
    v = add(mul(w, [0, 1], u), mul(-w, sin2, derivative(u)))
    z = mul(-w, derivative(v))
    re3 = mul(-3, d, u)
    im3 = add(v, mul(-1, d, d, d))
    re4 = add(mul(d, d, d, d), mul(-4, d, v), mul(-3, sin2, u, u))
    im4 = add(z, mul(-6, d, d, u))
    return [mul(d, d),
            add(mul(d, d, d, d), mul(sin2, u, u)),
            add(mul(sin2, re3, re3), mul(im3, im3)),
            add(mul(re4, re4), mul(sin2, im4, im4))]


def mesh(coeff):
    values = []
    for index in range(257):
        z = Q(index-128, 128)
        y = Q(0)
        for a in reversed(coeff):
            y = y*z+a
        values.append(y)
    assert min(values) >= 0
    peak = max(values)
    return values.index(peak), peak


def split(row):
    # Add instead of averaging, then restore a common denominator.
    left, right = [], []
    while row:
        power = len(row)-1
        left.append(row[0] << power)
        right.append(row[-1] << power)
        row = [x+y for x, y in zip(row, row[1:])]
    return left, right[::-1]


def bernstein(coeff):
    degree = len(coeff)-1
    # Substitute z=2x-1, then expand powers of x in the Bernstein basis.
    powers = [2**i*sum(a*comb(j, i)*(-1)**(j-i)
                         for j, a in enumerate(coeff) if j >= i)
              for i in range(degree+1)]
    base = [sum(Q(comb(r, j), comb(degree, j))*powers[j] for j in range(r+1))
            for r in range(degree+1)]
    assert base[0] == sum(a*(-1)**j for j, a in enumerate(coeff))
    assert base[-1] == sum(coeff)
    den = lcm(*(a.denominator for a in base))
    rows = [[int(a*den) for a in base]]
    for _ in range(8):
        rows = [piece for row in rows for piece in split(row)]
        den <<= degree
    assert len(rows) == 256
    return Q(max(map(max, rows)), den)


def guards():
    # The elementary slope extrema and adjustment values are rational.
    for x, expected in [(1, -1), (Q(-1, 2), 1), (-1, Q(1, 27))]:
        assert Q(-4*x**4+36*x**3-21*x*x-50*x+12, 27) == expected
    for s in (-WIDTH, WIDTH):
        for r in (-WIDTH, WIDTH):
            u, v = (2*s-2*r)/3, (s+2*r)/3
            assert u+v == s and -u/2+v == r
    weights = (Q(23, 27), Q(25, 54), Q(1, 3), Q(1, 54))
    for j in range(4):
        delta = WIDTH*(Q(4, 3)*Q(2, 5)**j+Q(6, 5)**j)
        bound = A*sum(b*Q(2*l, 5)**j for l, b in enumerate(weights, 1)) if j else A
        assert delta < Q(".0005") and bound+delta < Q(".3")
    h = Q(".3")
    assert Q(".0005")*(1+14*h+18*h*h+4*h**3) < Q(".004")
    assert Q(".2491")+Q(".0005") < Q(1, 4)
    assert Q(".245")+Q(".004") < Q(1, 4)
    assert Q(".151")*Q(6, 5)**3 > Q(1, 4)
    assert Q(".4")-Q(".151") == A and A+WIDTH < 1


def atan(q):
    terms = [Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(25)]
    return sum(terms[:-1]), sum(terms)


def edges(N):
    a, b = atan(5), atan(239)
    pi = (16*a[0]-4*b[1], 16*a[1]-4*b[0])
    B = [(Q(5, 8)*p)**2 for p in pi]
    cost = Q(160, N)
    negative = [h*(A*A-(A+WIDTH)**2)+cost for h in B]
    positive = [h*(A*A-(A-WIDTH)**2)-cost for h in B]
    other = [h*(Q(".551")**2-(A/27+WIDTH)**2)-cost for h in B]
    data = []
    for pair, rounding in [(negative, ceil), (positive, floor), (other, floor)]:
        x, y = [rounding(z*SCALE) for z in pair]
        assert x == y
        data.append(x)
    good = (max(negative) < Q("-.00022") and min(positive) > Q(".00022")
            and min(other) > Q("1.16"))
    return [N, *data], good


def proofs():
    guards()
    tests, controls, misses = [], [], []
    limits = [[".2491", ".245", ".245", ".245"], [".152", ".2499", ".2499", ".2499"]]
    for n in (0, 1):
        for j, coeff in enumerate(lengths(n), 1):
            index, peak = mesh(coeff)
            high = bernstein(coeff)
            limit = Q(limits[n][j-1])**2
            assert peak <= high and (limit*SCALE).denominator == 1
            tests.append([n, j, len(coeff)-1, index, ceil(peak*SCALE), int(limit*SCALE)])
            if high >= limit:
                misses.append(("Bernstein", n, j, high))
            low = Q(".24") if n else Q(".20") if j == 4 else Q(".17")
            if ((n == 0 and j > 1) or j == 4) and peak <= low**2:
                misses.append(("mesh", n, j))
    for N in (10**6, 2*10**6, 10**8):
        row, good = edges(N)
        controls.append(row)
        if not good:
            misses.append(("control", N))
    assert len(tests) == 8 and len(controls) == 3
    print("475 forecast misses", misses)
    return tests, controls


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = proofs()
    save("tests.csv", "n j degree grid peak limit", tests)
    save("controls.csv", "N negative positive opposite", controls)
