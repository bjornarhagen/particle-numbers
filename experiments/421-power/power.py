"""421. Predict mean power before and after a single self-convolution."""
import csv
from fractions import Fraction as F
from itertools import product
from math import ceil, factorial, floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
PRIMES = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
          43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97}
OLD = {4: ((11, 15), (7, 14)), 7: ((29, 18), (14, 16)),
       8: ((37, 19), (15, 16)), 10: ((57, 20), (21, 17))}
UNIT = 10**9
EPS = F(1, 1024)
GRID = 1 << 120


def reference(m):
    n = m*m
    j = 4*n
    length = (n+1)//2
    h = [0]*j
    for a, b, c, d in product(range(-m, m+1), repeat=4):
        h[(a*a+b*b+c*c+d*d) % j] += 1
    for i in range(length):
        h[2*i+1] -= 8*(2*i+2)
    h[2] -= 24
    h[1] += 32
    p = (2*m+1)**4-8*length*(length+1)+8
    t = (j-1).bit_length()
    u = (t-1).bit_length()
    assert 2**(t-1) < j <= 2**t and 2**(u-1) < t <= 2**u
    g = 8*j*min(2+(t+1)//2, 6+16*u)
    assert sum(h) == p and min(h) >= 0 and max(h) <= min(g, p)
    assert min(g, p) >= 2560 and h[0] == 17 and h[1] == h[4] == 24
    for k in range(1, n+1):
        assert h[k] == 0 if k in PRIMES else h[k] >= 24
    return h, p, g


def degree(w):
    a, b, m = F(1), w, 1
    while b < 2:
        a, b = b, 2*w*b-a
        m += 1
    assert a < 2 <= b < F(5, 2)
    return m, b


def evaluate(m, x):
    a, b = F(1), x
    for _ in range(1, m):
        a, b = b, 2*x*b-a
    return b


def additive_sum(m, x):
    a, b, total = F(0), F(1), F(0)
    for _ in range(m):
        total += b
        a, b = b, 2*x*b-a
    return total


def outward(low, high):
    scale = 1 << 150
    return F(floor(scale*low), scale), F(ceil(scale*high), scale)


def pi_bounds():
    def angle(q):
        value = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(128))
        return value, value+F(1, 257*q**257)

    a, b = angle(5)
    c, d = angle(239)
    return outward(16*a-4*d, 16*b-4*c)


def sine(arg):
    lo, hi = arg
    x = (lo+hi)/2
    coefficients = (0, 1, 0, -1)
    # Horner evaluation of the degree 48 Taylor polynomial.
    num, den = coefficients[0], 1
    for degree in range(48, 0, -1):
        den *= degree*x.denominator
        num = num*x.numerator+coefficients[(degree-1) % 4]*den
    mid = F(num, den)
    error = x**49/factorial(49)+(hi-lo)/2
    return outward(mid-error, mid+error)


def enclose(lo, hi):
    return floor(lo*GRID), ceil(hi*GRID)


def pulse(j, shape):
    if shape == 0:
        a = F(1, 3)
        peak = (1-a*a)/(1-a**j)
        power = [(peak*a**l-a*(l == j-1))**2 for l in range(j)]
        assert sum(power) == 1
        return [enclose(v, v) for v in power]

    # Magnitudes in the even sine quotient only need first quadrant sines.
    pi = pi_bounds()
    table = [sine(tuple(p*i/j for p in pi)) for i in range(1, j//2+1)]

    def value(i):
        k = min(i % j, -i % j)
        assert 1 <= k <= j//2
        return table[k-1]

    powers = []
    for l in range(j):
        if l % 2:
            v = GRID//4 if l in (1, j-1) else 0
            powers.append((v, v))
        else:
            a, b = value(1-l)
            c, d = value(1+l)
            assert a > 0 and c > 0
            lo, hi = value(2)
            powers.append(enclose((lo/(j*b*d))**2, (hi/(j*a*c))**2))
    return powers


def precision(n, m, w, normalizer):
    def joint(e):
        x = w+(w+1)*e
        return (evaluate(m, x)-normalizer+e*additive_sum(m, x))/normalizer

    def bits(limit):
        b = 0
        while joint(F(1, 2**b)) > limit:
            b += 1
        e = F(1, 2**b)
        assert joint(e) <= limit < joint(2*e)
        return b

    b = bits(EPS/2)
    old = bits(F(1, 128))
    gamma = F(1, 2**b)
    pos = (16*(n+1)*1024-1).bit_length()
    assert F(1, 2**pos) <= EPS/(16*(n+1)) < F(2, 2**pos)
    d = m*(m+1)//2
    assert joint(EPS/(38*d)) <= EPS/2
    return pos, b, old, floor(UNIT*joint(gamma)), floor(UNIT*joint(2*gamma))


def powers(h, scale, w, m, normalizer):
    result = []
    for k, coefficient in enumerate(h):
        x = w-(w+1)*F(coefficient, scale)
        gain = evaluate(m, x)/normalizer
        assert abs(gain) <= 1
        if coefficient >= 24:
            assert abs(gain) <= F(1, 2)
        if k in (1, 4):
            assert gain == 1/normalizer
        if 1 <= k <= len(h)//4:
            if k in PRIMES:
                assert gain == 1
            else:
                assert gain**2 <= F(1, 4) and gain**4 <= F(1, 16)
        result.append(enclose(gain**2, gain**2))
    return result


def allowance():
    c, a = F(635, 1000), F(501, 1000)**2
    for s in (0, a, 2*a, 1-c*c):
        k = s//a
        bound = F(1, 16)*(1-s)**2+k*a*a+(s-k*a)**2
        assert bound < F(146, 1000)
    assert c**4 > F(1625, 10000)
    r = 3*EPS+EPS**2
    error = EPS+2*r+r*r
    assert error < F(8, 1000)
    return error


def reports(gains, base, shape):
    j = len(base)
    assert sum(a for a, _ in base) <= GRID <= sum(b for _, b in base)
    assert base[0][0] > GRID*F(635, 1000)**2
    assert max(b for _, b in base[1:]) < GRID*F(501, 1000)**2
    error = allowance()
    w, q = {}, {}
    groups = ([], [])
    for n in range(1, j//4+1):
        values = []
        for side in (0, 1):
            terms = [g[side]*base[(k-n) % j][side] for k, g in enumerate(gains)]
            values.append((F(sum(terms), GRID**2),
                           F(sum(v*v for v in terms), GRID**4)))
        (wl, ql), (wh, qh) = values
        assert 0 <= wl <= wh and 0 <= ql <= qh
        w[n], q[n] = floor(wl*UNIT), floor(ql*UNIT)
        assert w[n] == floor(wh*UNIT) and q[n] == floor(qh*UNIT)
        if n in PRIMES:
            assert ql > F(1625, 10000) and ql-error > F(154, 1000)
            groups[0].append(n)
        else:
            assert qh < F(146, 1000) and qh+error < F(154, 1000)
            groups[1].append(n)
        if shape and j//4 >= 23 and n in (4, 23):
            assert wl > F(564, 1000) if n == 4 else wh < F(559, 1000)
    prime, nonprime = groups
    reversed_pairs = sum(w[c] > w[p] for c in nonprime for p in prime)
    return (min(w[k] for k in prime), max(w[k] for k in nonprime),
            min(q[k] for k in prime), max(q[k] for k in nonprime),
            reversed_pairs, w[4], w.get(23, -1), q.get(19, -1), q.get(49, -1))


def save(name, columns, rows):
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    lamps, margins = [], []
    for size, control in OLD.items():
        h, p, g = reference(size)
        n, j = size**2, len(h)
        waves = [pulse(j, shape) for shape in (0, 1)]
        for mode, scale in enumerate((p, g)):
            w = F(scale+24, scale-24)
            m, normalizer = degree(w)
            limits = precision(n, m, w, normalizer)
            assert (m, limits[2]) == control[mode]
            assert j*j == 4*j*n
            margins.append((size, mode, n, j, scale, m, *limits,
                            m*j*j, j*j, j*n, 2*j+(m+1)*j*j))
            gains = powers(h, scale, w, m, normalizer)
            for shape, base in enumerate(waves):
                lamps.append((size, mode, shape, *reports(gains, base, shape)))
    assert len(lamps) == 16 and len(margins) == 8
    save("lamps.csv", "M mode shape Wprime9 Wnonprime9 Qprime9 Qnonprime9 "
         "reversed W4 W23 Q19 Q49", lamps)
    save("margins.csv", "M mode N J H degree position_bits joint_bits old_bits "
         "at9 double9 filter extra bank total", margins)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
