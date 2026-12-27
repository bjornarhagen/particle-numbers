"""Build paired binary launches and compare their local readings exactly."""
import csv
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
S = 1 << 256


class Interval:
    """Endpoints in units of 1/S. All division uses positive intervals."""

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        return Interval(self.lo+other.lo, self.hi+other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        vals = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(vals)//S, -(-max(vals)//S))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * Interval(S*S//other.hi, -(-S*S//other.lo))

    def sqrt(self):
        return Interval(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def strict_floor(self, label):
        k = self.lo//S
        if not k*S < self.lo <= self.hi < (k+1)*S:
            raise ArithmeticError(("unresolved floor", label))
        return k


def num(a, b=1):
    return Interval(a*S//b, -(-a*S//b))


def atan(x):
    assert 0 <= x.lo <= x.hi <= S//2
    # 96 terms give a lower sum. All arguments used are at most 1/3.
    square = x*x
    term = x
    value = num(0)
    for i in range(96):
        value = value + num((-1)**i, 2*i+1)*term
        term = term*square
    return Interval(value.lo, (value+term/num(193)).hi)


PI = num(16)*atan(num(1, 5)) - num(4)*atan(num(1, 239))


def multiply(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def parameters():
    def equation(u):
        return 16*S*u**3 - 3*(3*S*S-u*u)**2

    a, b = S//2, S
    while b-a > 1:
        mid = (a+b)//2
        if equation(mid) < 0:
            a = mid
        else:
            b = mid
    assert equation(a) < 0 < equation(b)
    t = Interval(a, b)
    beta = PI/num(2) - num(2)*atan((num(1)-t)/(num(1)+t))
    unit = (num(1)-t*t)/(num(1)+t*t), num(2)*t/(num(1)+t*t)
    assert unit[0].lo > 0 and unit[1].lo > 0

    def coefficient(scale, angle):
        x, y = num(2)+angle[0], angle[1]
        norm = x*x+y*y
        return multiply(scale, (x/norm, y/norm))

    return (beta, coefficient((num(0), num(-2)), unit),
            coefficient((num(1), num(0)), multiply(unit, unit)))


def phases(n):
    # Start at i and halve the angle until the step is 2π/n.
    x, y = num(0), num(1)
    for _ in range(n.bit_length()-3):
        x, y = ((num(1)+x)/num(2)).sqrt(), ((num(1)-x)/num(2)).sqrt()
    powers = [(x, y)]
    for _ in range(n.bit_length()-2):
        powers.append(multiply(powers[-1], powers[-1]))
    for j in range(1, n):
        z = num(1), num(0)
        for i, power in enumerate(powers):
            if j & (1 << i):
                z = multiply(z, power)
        yield z


def masks(n, beta, first, second):
    d = 2+3*(num(n)*beta/(num(2)*PI)-num(1, 6)).strict_floor((n, "d"))
    floors = [0]
    for j, w in enumerate(phases(n), 1):
        v = multiply(w, w)
        # Dividing by i takes the imaginary part to the real part.
        i1 = multiply(first, (w[0]-num(1), w[1]))[1]
        i2 = multiply(second, (v[0]-num(1), v[1]))[1]
        p = num(j, 2) + num(n)*(i1+i2/num(2))/(num(8)*PI)
        floors.append(p.strict_floor((n, j)))
    floors.append(n//2)
    bits = [y-x for x, y in zip(floors, floors[1:])]
    assert len(bits) == n and set(bits) == {0, 1} and sum(bits) == n//2

    def translate(sign):
        counts = [0]*(3*n)
        for j, bit in enumerate(bits):
            for offset in (0, 1, d):
                counts[(3*j+sign*offset) % (3*n)] += bit
        assert max(counts) == 1 and sum(counts) == 3*n//2
        return "".join(map(str, counts))

    return n, d, "".join(map(str, bits)), translate(1), translate(-1)


def shifted(bits, i, length):
    i %= length
    return (bits >> i) | ((bits & ((1 << i)-1)) << (length-i))


def pairs(word):
    length = len(word)
    ones = int(word[::-1], 2)
    zeros = ones ^ ((1 << length)-1)
    for i in range(length):
        usual = shifted(ones, i, length)
        adaptive = (usual & ones) | (shifted(ones, 2*i+1, length) & zeros)
        row = []
        for later in (usual, adaptive):
            for initial in (zeros, ones):
                row.extend(((initial & ~later).bit_count(), (initial & later).bit_count()))
            assert sum(row[-4:]) == length
        yield tuple(row)


def compare(n, c, d):
    rows = []
    for i, (left, right) in enumerate(zip(pairs(c), pairs(d), strict=True)):
        assert left == right, (n, i)
        rows.append((n, i, *left))
    for j in range(2, 6):
        assert sum(row[j] for row in rows) == (3*n//2)**2
    moved = list(c)
    moved[c.index("1")] = "0"
    moved[c.index("0")] = "1"
    assert moved.count("1") == c.count("1")
    control = next((i for i, count in enumerate(pairs("".join(moved)))
                    if count[:4] != rows[i][2:6]), -1)
    return rows, control


def moment(word, q):
    values = [6 if b == "1" else -6 for b in word]
    current = sum(values[:q])
    total = 0
    for j, old in enumerate(values):
        total += current**3
        current += values[(j+q) % len(values)] - old
    assert current == sum(values[:q])
    return F(total, len(values)*q**3)


def enumerate_scores(c, d, q):
    length = len(c)
    all_starts = (1 << length)-1
    reports = [[shifted(int(w[::-1], 2), i, length) for i in range(q)] for w in (c, d)]
    interval = point = 0
    for i, j, k in product(range(q), repeat=3):
        reduced = []
        for want, offsets in enumerate(reports):
            x, y, z = offsets[i], offsets[j], offsets[k]
            # One bit per starting position. Odd parity means a positive product.
            plus = x ^ y ^ z
            hits = (plus if want else all_starts ^ plus).bit_count()
            interval += hits
            point += hits + (0 if want else length)
            hist = []
            for u, v in ((x, y), (x, z), (y, z)):
                counts = [(a & b).bit_count() for a in (all_starts ^ u, u)
                          for b in (all_starts ^ v, v)]
                assert sum(counts) == length
                hist.append(counts)
            reduced.append(hist)
        # Equality gives optimal score 1/2. The extra all-zero observations
        # for point readings also agree.
        assert reduced[0] == reduced[1]
    return F(interval, 2*length*q**3), F(point, 4*length*q**3)


def margins():
    lo, hi = F(PI.lo, S), F(PI.hi, S)
    root = num(2).sqrt()
    r, s = F(root.lo, S), F(root.hi, S)
    assert F(25, 8) < lo < hi < F(22, 7) and F(1414, 1000) < r < s
    coeff = (0, 0, 0, 10, -15, 6)
    assert sum(F(x, i+1) for i, x in enumerate(coeff)) == F(1, 2)
    square = sum(F(x*y, i+j+1) for i, x in enumerate(coeff) for j, y in enumerate(coeff))
    assert square == F(181, 462) and 4*hi*48**2*(square/4-F(1, 64)) < 2500
    assert 10*hi < 32 < 8*lo*F(9, 4)
    assert r*((F(9, 2)**3-8)/3-F(5, 2)) > 32
    alpha, m, growth = F(1, 4), F(11, 2), F(13, 5)
    for offset, limit in ((alpha**2+m*m, F(501, 16)), (alpha**2, 61)):
        assert max(1+offset, abs(1+offset-3*F(451, 100)**2)) <= limit
    assert F(501, 16)/(2*m)-alpha < growth and 61/(growth+alpha) < 22
    assert 1/(m*m)+8*hi/(2*m) < 4
    assert 24*growth < 91*(F(2, 3)+F(2, 81))
    eps = F(1, 16384)
    assert 21*8*hi < 528 and F(45*528*2**91, 2**120) < eps < F(1, 100)
    assert sum(F(4**j, factorial(j)) for j in range(11)) > 54 and 54**3 > 150000
    assert 5000 < 71**2 and 8*hi*(71+8)**2 < (4*120)**2
    assert F(897, 1000)+F(2500, 150000)+20*hi*eps**3+120*eps < F(939, 1000)
    assert 3*6**2*42*8 == 36288
    assert 192*F(414, 1000)/F(22, 7)**3-F(72576, 2**21) > F(5, 2)
    assert F(5, 2*864) > F(28, 10000) and F(5, 2*1728) > F(14, 10000)
    return 192*(r-1)/hi**3, 192*(s-1)/lo**3


def save(name, fields, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    limit = margins()
    params = parameters()
    launches, windows, bounds, misses = [], [], [], []
    for n in (16, 32, 64, 128, 256, 512, 1024):
        row = masks(n, *params)
        launches.append(row)
        c, d = row[-2:]
        counts, lag = compare(n, c, d)
        windows.extend(counts)
        q = 3*n//8
        x, y = moment(c, q), moment(d, q)
        gap = y-x
        for z in limit:
            assert abs(x+z)*n <= 36288 and abs(y)*n <= 36288
            assert gap >= z-F(72576, n)
        scores = F(1, 2)+gap/864, F(1, 2)+gap/1728
        assert all(0 <= p <= 1 for p in scores)
        if n <= 64:
            assert enumerate_scores(c, d, q) == scores
        bounds.append((n, x, y, *scores, lag))
        if lag < 0:
            misses.append((n, "moved mark"))
        if n >= 64 and gap <= 0:
            misses.append((n, "positive gap"))
        if n >= 256 and gap <= F(5, 2):
            misses.append((n, "gap above 5/2"))
    assert len(launches) == len(bounds) == 7 and len(windows) == 6096
    save("masks.csv", "N d b C D", launches)
    save("windows.csv", "N i n00 n01 n10 n11 a00 a01 a10 a11", windows)
    save("bounds.csv", "N R_C R_D intervals points control_lag", bounds)
    print("358 wrote 7 mask pairs, 6096 ordinary and adaptive rows and 7 score rows")
    print("misses", misses)


if __name__ == "__main__":
    main()
