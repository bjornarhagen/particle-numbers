"""Replay the sample rotations by differences and the raw errors in four-site cycles."""

import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
S = 1 << 288
ONE = S, S
ZERO = 0, 0


def load(name, fields, n):
    with (BASE/name).open(encoding="ascii", newline="") as stream:
        data = list(csv.reader(stream))
    assert data[0] == fields.split() and len(data) == n+1
    for row in data[1:]:
        assert len(row) == len(data[0])
        for key, value in zip(data[0], row):
            if key != "test":
                assert str(int(value)) == value
    return iter(data[1:])


def add(*args):
    return sum(x[0] for x in args), sum(x[1] for x in args)


def diff(x, y):
    return x[0]-y[1], x[1]-y[0]


def scale(x, n, d=1):
    assert d > 0
    a, b = n*x[0], n*x[1]
    return min(a, b)//d, -(-max(a, b)//d)


def rational(x):
    return scale(ONE, x.numerator, x.denominator)


def mul(x, y):
    v = [a*b for a in x for b in y]
    return min(v)//S, -(-max(v)//S)


def agree(x, y):
    assert max(x[0], y[0]) <= min(x[1], y[1])


def tick(n, x):
    y = 2*n*S
    assert y-S < 2*10**12*x[0] <= 2*10**12*x[1] < y+S, (n, x)


def pi_range():
    result = error = F(0)
    for q in (2, 3):
        term = F(4, q)
        for j in range(128):
            result += term/(2*j+1)
            term /= -q*q
        error += term/257
    return floor(result*S), ceil((result+error)*S)


PI = pi_range()
assert 3*S < PI[0] <= PI[1] < 4*S


@lru_cache(None)
def sincos(x):
    mid = (x[0]+x[1])//2
    uncertainty = x[1]-mid
    divisions = 0
    while abs(mid) > S << divisions:
        divisions += 1
    arg = scale((abs(mid), abs(mid)), 1, 1 << divisions)
    square = mul(arg, arg)

    def alternating(parity):
        value = term = arg if parity else ONE
        for j in range(1, 41):
            k = 2*j+parity
            term = scale(mul(term, square), -1, k*(k-1))
            if j < 40:
                value = add(value, term)
        return value[0], add(value, term)[1]

    sn, cs = alternating(1), alternating(0)
    for _ in range(divisions):
        sn, cs = scale(mul(sn, cs), 2), diff(mul(cs, cs), mul(sn, sn))
    if mid < 0:
        sn = scale(sn, -1)
    widening = -uncertainty, uncertainty
    return add(sn, widening), add(cs, widening)


def cube_root(q):
    n = floor(q*S**3)
    x = 1 << ((n.bit_length()+2)//3)
    while True:
        step = (2*x+n//(x*x))//3
        if step >= x:
            assert x**3 <= q*S**3 < (x+1)**3
            return x, x+1
        x = step


def collect(changes, unit, shift):
    """Use a single list of measured site angles in both directions."""
    multiplicities = Counter(value-changes[j-1] for j, value in enumerate(changes))
    assert sum(d*f for d, f in multiplicities.items()) == 0
    real = imag = ZERO
    for d, freq in multiplicities.items():
        x = add(scale(unit, d.numerator, d.denominator), shift)
        s, c = sincos(x)
        real, imag = add(real, scale(c, freq)), add(imag, scale(s, freq))
    return real, imag


def site_changes(tag, n, size):
    # Multipliers of pi in the phase relative to the carrier.
    output = [0]*size
    side = 1 if n == 3 else -1
    if tag.startswith("erase"):
        for j in range(int(tag[-1])):
            output[j] = F(-2*j*n, size)
    elif tag in ["apart", "pair"]:
        output[0] = F(side*2, 3)
        output[2 if tag == "apart" else 1] = F(side*4, 3)
    elif tag != "clean":
        turns = {"half": F(1, 4), "thirds": F(1, 3),
                 "quarters": F(3, 8), "full": F(1, 2)}
        for j in range(3):
            output[j] = (j+1)*side*turns[tag]
    return output


def site_case(size, tag, row):
    eps2 = F(1, 1 << 240)
    norm2 = eps2+1
    # For B=0 the square integral is 1+eps^2, and the flat part has v=0.
    r2 = eps2/norm2
    assert (1-eps2)**2*eps2 < r2 < eps2
    erased = {"erase2": 2, "erase3": 3}.get(tag, 0)
    assert row[:3] == [str(size), tag, str(erased)]
    measured = [0 if j < erased else r2 for j in range(3)]
    assert measured.count(0) == erased and max(measured) <= r2
    assert 4*r2 < 4*eps2
    answers = []
    for n in [3, 4]:
        changes = site_changes(tag, n, size)
        xy = collect(changes, PI, scale(PI, 2*n-7, size))
        answers.append(xy)
        assert xy[0][0] > 0
        if tag in ("pair", "apart") and n == 3:
            im = collect(changes, PI, ZERO)[1]
            if tag == "pair":
                assert im[0] > 0
                agree(mul(im, im), rational(F(27, 4)))
            else:
                agree(im, ZERO)
    (x, y), (p, q) = answers
    assert mul(y, q)[1] < 0
    if erased == 0:
        agree(x, p)
        agree(add(y, q), ZERO)
    if tag == "clean":
        assert y[1] < 0
    if tag == "full":
        assert y[0] > 0
    for entry, box in zip(row[3:], (x, y, p, q)):
        tick(int(entry), box)
    return y[0] > 0


def raw_controls(size, root, index, slope):
    K = scale(PI, slope.numerator, slope.denominator)
    half = scale(PI, 1, 2)
    t = scale(half, 3)
    cubic = mul(mul(t, mul(t, t)), add(ONE, scale(K, 2, size)))
    bound = diff(half, add(scale(mul(PI, K), 3, size), scale(cubic, 1, 6*size**2)))
    linear = add(K, half, PI, mul(K, PI))
    loss = add(scale(linear, 4, 5*root), rational(F(4, 25)))
    assert bound[0] > loss[1]
    if size == 400 and index == 8:
        assert 100*bound[0] > 149*S and 100*loss[1] < 88*S
    return diff(bound, loss)


def quad_control(size, root):
    nu = F(2, root)
    pair = []
    for sign in (1, -1):
        samples = [(1+nu, 0), (1, sign*nu), (1-nu, 0), (1, -sign*nu)]
        re = im = 0
        for j, (x, y) in enumerate(samples):
            u, v = samples[j-1]
            re += x*u+y*v
            im += y*u-x*v
        x = rational(re*(size//4))
        y = rational(im*(size//4))
        sn, cs = sincos(scale(PI, -sign, size))
        if sign == 1:
            assert sn[1] < 0
        pair.append((diff(mul(cs, x), mul(sn, y)), add(mul(sn, x), mul(cs, y))))
    (r, i), (u, v) = pair
    agree(r, u)
    agree(i, scale(v, -1))
    assert i[0] > 0 > v[1]
    return i


def rates_case(size, root, k, q, row):
    J, index, top, bot, b, d, safe, cost, groups, angle, raw, quad = map(int, row)
    assert (J, index, top, bot) == (size, k, q.numerator, q.denominator)
    B = max(F(0), (J-(J-2)*q)/J)
    assert (b, d) == (B.numerator, B.denominator)
    assert bool(b) == (k < 8)
    if k == 6:
        assert B*J == 1 and B**3 == B**2/J
    f3 = B**3 if J*B <= 1 else B**2/J
    assert safe**3 <= f3*10**36 < (safe+1)**3
    if k <= 4:
        assert groups == max(8, (J*b)//(6*d)) and 8 <= groups <= J//3
        length = F(1)
        if k > 1:
            length = (B+4-4*q+F(15*groups-5, J))/(3-2*q)
        assert 0 < length <= 70*B
        cost3 = (2*length)**3/groups
        changes = [0, 1, -1]*groups
        unit = cube_root(F(8, groups))
    else:
        assert q >= 1 and groups == 0
        cost3 = F(10*b, d+2*b)**3
        changes = [1, 2, 3]
        unit = scale(PI, 1, 2)
    assert cost3 <= 400**3*f3
    assert (cost-1)**3 < cost3*10**45 <= cost**3
    changes.extend([0]*(J-len(changes)))
    beta = scale(PI, 1, J)
    sn, cs = sincos(beta)
    imag = collect(changes, unit, ZERO)[1]
    assert mul(imag, cs)[0] > J*sn[1]
    shift = collect(changes, unit, scale(beta, -1))[1]
    assert shift[0] > 0
    tick(angle, shift)
    tick(raw, raw_controls(size, root, k, q))
    tick(quad, quad_control(size, root))
    return cost3, f3


def parameters(n):
    return (F(0), F(1, 2), F(3, 4), F(n-2, n), F(n*n-1, n*n), F(1),
            F(n-1, n-2), F(n**3-n+2, n*n*(n-2)), F(n, n-2), F(n+4, n))


def audit(details):
    sites = load("sites.csv", "J test zeros rx3_12 iy3_12 rx4_12 iy4_12", 45)
    rates = load("rates.csv", "J k kn kd bn bd safe15 cost15 m margin12 raw12 quad12", 50)
    misses, last, prev_scaled = [], [], None
    for root in (20, 32, 64, 128, 256):
        size = root**2
        for name in ("clean", "erase2", "erase3", "apart", "pair",
                     "half", "thirds", "quarters", "full"):
            row = next(sites)
            if site_case(size, name, row) != (name in {"quarters", "full"}):
                misses.append((size, name))
            if details:
                print("436 sites", *row)
        panels = parameters(size)
        assert sorted(set(panels)) == list(panels)
        ratios = []
        for k, q in enumerate(panels):
            row = next(rates)
            c3, f3 = rates_case(size, root, k, q, row)
            if k < 8:
                ratios.append(c3/f3)
            if k == 7:
                scaled = size**3*f3
                if prev_scaled is not None and scaled >= prev_scaled:
                    misses.append((size, "decay"))
                prev_scaled = scaled
            if details:
                print("436 rates", *row)
        if (not 70**3 < ratios[4] < 75**3 or
                [k for k, value in enumerate(ratios) if value >= ratios[4]] != [4]):
            misses.append((size, "peak"))
        if (size == 400 and ratios[3] >= 50**3) or (size > 400 and ratios[3] <= 50**3):
            misses.append((size, "fifty"))
        if last:
            for k in [5, 6]:
                if ratios[k] <= last[k]:
                    misses.append((size, k, "increase"))
        last = ratios
    assert next(sites, None) is None and next(rates, None) is None
    print("436 checked 45 site tests and 50 rates")
    print("Forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
