"""Audit both speed cutoffs by direct sums, squared distances and linear segments."""

import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, floor, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
TICK = 10**30
FLOOR = Q(1, 1 << 72)

# Independent enclosures from the checker of experiment 439.
S = 1 << 300
ONE = S, S
ZERO = 0, 0


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def sub(x, y):
    return x[0]-y[1], x[1]-y[0]


def neg(x):
    return -x[1], -x[0]


def scale(x, p, q=1):
    assert q > 0
    a, b = x[0]*p, x[1]*p
    return min(a, b)//q, -(-max(a, b)//q)


def factor(x, q):
    return scale(x, q.numerator, q.denominator)


def times(x, y):
    corners = (x[0]*y[0], x[0]*y[1], x[1]*y[0], x[1]*y[1])
    return min(corners)//S, -(-max(corners)//S)


def divide(x, y):
    assert y[0] > 0
    return times(x, (S*S//y[1], -(-S*S//y[0])))


def pi():
    total = remainder = Q(0)
    for k in (2, 3):
        term = Q(4, k)
        for i in range(128):
            total += term/(2*i+1)
            term /= -k*k
        remainder += term/257
    return floor(total*S), ceil((total+remainder)*S)


PI = pi()
assert 3*S < PI[0] <= PI[1] < 4*S


@lru_cache(None)
def direction(q):
    """Cosine and sine at pi*q by smaller angles and repeated doubling."""
    if q < 0:
        x, y = direction(-q)
        return x, neg(y)
    x = factor(PI, q)
    count = 0
    while x[1] > S:
        x = scale(x, 1, 2)
        count += 1
    square = times(x, x)

    def series(parity):
        value = step = x if parity else ONE
        for i in range(1, 41):
            j = 2*i+parity
            step = scale(times(step, square), -1, j*(j-1))
            if i < 40:
                value = add(value, step)
        assert step[0] >= 0
        return value[0], value[1]+step[1]

    c, s = series(0), series(1)
    for _ in range(count):
        c, s = sub(times(c, c), times(s, s)), scale(times(c, s), 2)
    return c, s


def power(distance, width, epsilon):
    v2 = ZERO
    if abs(2*distance) < width:
        co = direction(2*distance/width)[0]
        v2 = factor(add(ONE, co), 1/width)
    return factor(add(v2, factor(ONE, epsilon**2)), 1/(1+epsilon**2))


def root(x):
    a = isqrt(S*x[0])
    b = isqrt(S*x[1])+1
    assert 0 < a*a <= S*x[0] <= S*x[1] < b*b
    return a, b


def data(name, fields, count):
    names = fields.split()
    with (ROOT/name).open(encoding="ascii", newline="") as f:
        rows = list(csv.reader(f))
    assert len(rows) == count+1 and rows[0] == names
    for line in rows[1:]:
        assert len(line) == len(names)
        row = tuple(s if label == "winner" else int(s) for label, s in zip(names, line))
        assert [str(item) for item in row] == line
        yield row


def cutoff(size, b, row):
    index, label, n, d, ap, bp, lost, largest, count, tests = row
    assert (index, label) == (size, b)
    long = Q(2*size, size+4)
    short = Q(size, 2)
    assert short/long == 1+size//4
    ratio = (Q(0), Q(1), 7*long/8, long*(size-1)/size,
             long*(size**2-1)/size**2, long, short/4, short-1,
             short-Q(1, size), short, short+1)[b]
    assert n == ratio.numerator and d == ratio.denominator
    a = max(Q(0), (short-ratio)/short)
    g = max(Q(0), (long-ratio)/long)
    assert ap == int(a > 0) == int(b <= 8)
    assert bp == int(g > 0) == int(b <= 4)
    assert (ratio == short) == (b == 9) and (ratio == long) == (b == 5)
    if g:
        alternatives = [0]
        for h in range(1, size+1):
            if 3*n*h >= (3-g)*d*size:
                alternatives.append(size-h+2)
        assert lost == max(alternatives)
        assert 3*(size-2*lost) >= size*g+3
    else:
        assert lost == -1
    lengths = []
    scale_lo, scale_hi = add(ONE, factor(PI, ratio))
    p = size//16
    for gap in range(1, size//4):
        while 16*p*scale_lo > size*S or 8*p*gap > size:
            p -= 1
        assert p >= 0 and 16*p*scale_hi <= size*S and 8*p*gap <= size
        assert 16*(p+1)*scale_lo > size*S or 8*(p+1)*gap > size
        lengths.append(p)
        assert 2*gap*(2*p+1) <= size
        assert size*S <= 16*gap*(p+1)*scale_lo
        upper = sum(-(-S//(j*j)) for j in range(p+1, size//(2*gap)+1))
        assert upper*(p+1) <= 2*S
        if a:
            assert 4*(p+1)*n < (2-a)*size*d
    assert largest == max(lengths) and count == lengths.count(0)
    pairs = sum(size if 2*i < size else size//2 for i in range(1, size//2+1))
    assert tests == pairs*(size//4)
    return ratio, a, g


def contrasts(size):
    for number, power_j in ((1, 0), (1, 1), (6, 2), (4, 2), (1, 2), (1, 3), (0, 0)):
        yield Q(number, size**power_j)


def moving_average(x, gap, radius):
    corner = Q(1, 4)

    def F(s):
        if s <= corner:
            return gap*s
        return gap*corner+(2-gap)*(s-corner)

    a, z = x-radius, x+radius
    area = Q(0)
    for b in (corner, z):
        if a < b <= z:
            area += (b-a)*(F(a)+F(b))/2
            a = b
    assert a == z
    return area/(2*radius)


@lru_cache(None)
def half_angles(size, gap):
    radius = FLOOR/(16*size)
    assert radius*size < 1
    squares = []
    opposite = 0
    for j in range(1+size//2):
        phase = moving_average(Q(j, size), gap, radius)
        assert 0 <= phase <= Q(1, 2)
        if phase == Q(1, 2):
            opposite += 1 if j in (0, size//2) else 2
        c = direction(2*phase)[0]
        squares.append(scale(sub(ONE, c), 1, 2))
    return squares, opposite


def check_first(size, U, gap, lengths, first):
    if U == ZERO:
        assert first == -1
        return
    budget = scale(U, 1, 128)

    def noise(j):
        r = root(lengths[j])
        if r[1] < budget[0]:
            return scale(ONE, 1, 2)
        assert r[0] > budget[1]
        return divide(budget, scale(r, 2))

    base = noise(0)
    assert 0 <= first < size//4
    for j in range(1, first+1 if first else size//4):
        uncertainty = add(base, noise(j))
        at_three = (1-gap)*j/(2*size)
        assert 0 <= at_three < Q(1, 2)
        assert at_three+gap*j/size < Q(1, 2)
        assert uncertainty[0] >= 0
        difference = gap*j*S/size
        if j == first:
            assert uncertainty[1] < difference
        else:
            assert uncertainty[0] > difference


def check_trial(size, info, lengths, gap, row):
    _, _, _, choice, ticks, first, peak, upper, opposite = row
    ratio, a, g = info
    v = g*g+g/size
    divisor = add(ONE, factor(PI, ratio))
    U = divide(factor(ONE, a*gap), root(divisor))
    if choice == "U":
        assert (a*gap)**2*S > v**2*divisor[1]
        assert 128*ticks*S < TICK*U[0] <= TICK*U[1] < 128*(ticks+1)*S
        grant = U
    else:
        if choice == "E":
            assert a*gap == v == 0
        else:
            assert choice == "V" and (a*gap)**2*S < v**2*divisor[0]
        assert 128*ticks <= TICK*v < 128*(ticks+1)
        grant = factor(ONE, v)
    check_first(size, U, gap, lengths, first)
    angles, zeros = half_angles(size, gap)
    assert opposite == zeros and 0 <= peak <= size//2
    squares = [times(a2, r2) for a2, r2 in zip(angles, lengths)]
    best = squares[peak]
    assert all(v2[1] < best[0] for j, v2 in enumerate(squares) if j != peak)
    assert upper > 0
    assert (upper-1)**2*S < best[0]*TICK**2 <= best[1]*TICK**2 < upper**2*S
    guaranteed = max(Q(64*grant[0], S), 16*FLOOR)
    assert 0 < FLOOR <= min(1, guaranteed/16)
    assert best[1] < (guaranteed-FLOOR/8)**2*S
    assert best[1] < (2*FLOOR+8*Q(U[0], S)+41*v)**2*S
    return v


def audit(details):
    cut = data("cutoffs.csv", "J b kn kd Apos Bpos lost pmax zero tests", 33)
    runs = data("approach.csv", "J b i winner safe30 first peak half30 opposite", 189)
    failed = []

    def forecast(name, ok):
        if not ok:
            failed.append(name)

    for m in (10, 20, 40):
        size = 4*m*m
        for b in range(11):
            row = next(cut)
            info = cutoff(size, b, row)
            if details:
                print("442 cutoff", *row)
            if b in [1, 3, 4]:
                forecast(("lost", size, b), row[6] < size//5 if b == 1 else row[6]+1 == size//2)
            expected = m*m//2 if b <= 5 else m*m
            forecast(("zero", size, b), row[8]+1 == expected)
            if b < 2:
                continue
            ratio, a, g = info
            width = 1/min(ratio, Q(size, 2))
            assert width <= Q(29, 50) and width*ratio >= 1
            lengths = [power(Q(j, size), width, FLOOR) for j in range(size//2+1)]
            assert min(r[0] for r in lengths) > 0
            for i, gap in enumerate(contrasts(size)):
                line = next(runs)
                assert line[:3] == (size, b, i)
                v = check_trial(size, info, lengths, gap, line)
                if details:
                    print("442 approach", *line)
                choice, _, first, peak, upper, opposite = line[3:]
                if b in [3, 4]:
                    predict = ("UUUVVVV" if b == 3 else "UUUUUVV")[i]
                    forecast(("winner", size, b, i), choice == predict)
                if a and gap:
                    allowed = (1,) if b > 5 or m == 10 else ((3,) if m == 20 else (10, 11))
                    forecast(("first", size, b, i), first in allowed)
                forecast(("opposite", size, b, i), opposite == 1)
                if not a*gap and b > 4:
                    forecast(("peak", size, b, i), peak == 2*m*m)
                lo, hi = Q(upper-1, TICK), Q(upper, TICK)
                if not gap and b in [3, 4]:
                    forecast(("peak", size, b, i), peak == m*m+1)
                    x, y = {3: (9, 11), 4: (18, 21)}[b]
                    forecast(("ratio", size, b, i), x < lo/v < hi/v < y)
                if gap == 1 and 6 <= b <= 8:
                    forecast(("peak", size, b, i), peak == [2, 1, 1][b-6])
                    multiplier = (2*m)**(2*b-11)
                    x, y = (Q(2), Q(5, 2)) if b == 6 else (9, 11)
                    forecast(("power", size, b), x < lo*multiplier < hi*multiplier < y)
    assert next(cut, None) is None and next(runs, None) is None
    print("442 checked 33 cutoffs and 189 trials")
    print("Forecast misses", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
