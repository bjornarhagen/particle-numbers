"""Exclude zeros by rectangles and test the remaining derivative matrix."""
import csv
import importlib.util
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE if (HERE/"series.py").exists() else HERE.parent/"395-oneleft"
P, M, T, X = 18, 192, 2**13, 2**18
GRID, S, FIELD, TIME = 2**96, 5*2**96, 2**40, 2**48
DEN = (2*T)**P
SLOPE = 8*S*DEN


def inputs():
    def read(name, fields, count):
        with (SOURCE/name).open(encoding="ascii", newline="") as f:
            rows = csv.reader(f)
            assert next(rows) == fields.split()
            result = [tuple(map(int, row)) for row in rows]
        assert len(result) == count and all(len(row) == len(fields.split()) for row in result)
        return result

    steps = read("steps.csv", "n b v e0 e1 e2 j cap coarse96 refined96", 160)
    ends = read("endpoint.csv", "n m field velocity", 770)
    assert [row[:2] for row in ends] == [(n, m) for n in (48, 160) for m in range(-M, M+1)]
    spec = importlib.util.spec_from_file_location("oneleft_series", SOURCE/"series.py")
    series = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(series)
    return steps, ends, series


def errors(steps, misses):
    y, k = 32*(GRID >> 60), 3*(GRID >> 60)
    divisor = 64*S**3
    output = []
    for n, row in enumerate(steps, 1):
        assert n == row[0] and row[7] == 1 and row[8]*256 < GRID
        residual = row[3]+row[4]+64*row[5]
        y = -(-(9*(divisor*y+GRID*residual))//(8*divisor))
        k = k+y-(-(GRID*residual)//(8*divisor))
        output.append((y, k))
    assert y*256 < GRID
    if y*10**8 >= GRID or k*10**7 >= GRID:
        misses.append("perturbation size")
    return output


def endpoints(ends, y, series):
    early = [a for n, m, a, v in ends if n == 48]
    assert 64*sum(early) < -S
    assert 64*(sum(early[::2])-sum(early[1::2])) > S
    a = [x for n, m, x, v in ends if n == 160]
    assert max(map(abs, a)) <= 2*S
    modes = dict(enumerate(a, -M))
    margin = -modes[1]-sum(abs(modes.get(1-i, 0)+modes.get(1+i, 0))
                           for i in range(1, M+2))
    assert 32*margin > S
    kinetic = sum(64*v*v + m*m*x*x for n, m, x, v in ends if n == 160)
    power = series.decode(series.encode(a)*series.encode(a[::-1]), 4*M+1)
    power[2*M] -= S*S
    bound = F(352, 7)*(F(kinetic, 128*S**2)+F(sum(c*c for c in power), 4*S**4))
    err = F(y, GRID)
    gap = F(939, 1000)-bound-4*err**2
    assert gap > 0 and gap**2 > 16*err**2*bound


@lru_cache(maxsize=65536)
def cosine(index, scale):
    """Two integer bounds in units of 1/scale for cos(pi*index/(2X))."""
    if index > 2*X:
        return cosine(4*X-index, scale)
    if index > X:
        lo, hi = cosine(2*X-index, scale)
        return -hi, -lo
    if index == X:
        return 0, 0
    if index == 0:
        return scale, scale
    a, b = cosine(2*index, scale)
    low, high = (scale+a)*scale//2, (scale+b)*scale//2
    return isqrt(low), min(scale, 1+isqrt(high-1) if high else 0)


@lru_cache(maxsize=512)
def harmonics(index, scale):
    return tuple((cosine((m*index) % (4*X), scale),
                  cosine((X-m*index) % (4*X), scale)) for m in range(-M, M+1))


def center(poly, index):
    bits = 120
    while True:
        scale = 1 << bits
        divisor = S*DEN*scale
        x, y, width_x, width_y = 0, 0, 0, 0
        for value, ((a, b), (c, d)) in zip(poly, harmonics(index, scale)):
            x += value*(a+b)
            y += value*(c+d)
            width_x += abs(value)*(b-a)
            width_y += abs(value)*(d-c)
        # x and y sum the endpoints of the component intervals.
        ix = (FIELD*x+divisor)//(2*divisor)
        iy = (FIELD*y+divisor)//(2*divisor)
        ex = abs(FIELD*x-2*ix*divisor)+FIELD*width_x
        ey = abs(FIELD*y-2*iy*divisor)+FIELD*width_y
        if 2*max(ex, ey) <= 3*divisor:
            return ix, iy
        bits *= 2


def weights(w):
    b = a = d = c = h = 0
    for j, row in enumerate(w):
        mass = sum(map(abs, row))
        dx = sum(abs(m*v) for m, v in enumerate(row, -M))
        b += j*mass
        a += dx
        d += j*(j-1)*mass
        c += j*dx
        h += sum(m*m*abs(v) for m, v in enumerate(row, -M))
    return b, a, d, c, h


def cover(n, w, y, b, a):
    @lru_cache(maxsize=256)
    def time_values(index):
        multipliers = [index**j*(2*T)**(P-j) for j in range(P+1)]
        return [sum(x*v for x, v in zip(col, multipliers)) for col in zip(*w)]

    pending = [(0, T, 0, X)]
    rows = []
    while pending:
        i, j, l, r = pending.pop()
        real, imag = center(time_values(i+j), l+r)
        # Multiply both sides of (3) by 14*T*X*S.
        temporal, spatial = 7*X*b*(j-i), 22*T*a*(r-l)
        clear = 14*T*X*((max(abs(real), abs(imag))-1)*(S//FIELD)-5*y)
        ok = clear > temporal+spatial
        if ok or (j-i == 1 and r-l == 1):
            rows.append((n, i, j, l, r, real, imag, int(ok)))
        elif r-l > 1 and (j-i == 1 or spatial >= temporal):
            mid = (l+r)//2
            pending.extend(((i, j, mid, r), (i, j, l, mid)))
        else:
            mid = (i+j)//2
            pending.extend(((mid, j, l, r), (i, mid, l, r)))
    time_values.cache_clear()
    return rows


def root(axis):
    def value(tick):
        n, tau = divmod(8*tick, TIME)
        return sum(v*tau**a*TIME**(P-a) for a, v in enumerate(axis[n][0]))

    lo, hi = 0, 6*TIME
    assert value(lo) > 0 > value(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        here = value(mid)
        if here == 0:
            return mid, mid
        if here > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def fill_hull(rows, boxes, axis, misses):
    zeros = [row for row in boxes if not row[-1]]
    bracket = root(axis)
    print("reference time in units of 2^-48", bracket)
    if not zeros:
        misses.append("empty hull")
        return [(*row, 0, 0, 0, 0, 0, *(bracket if row[0] == 1 else (0, 0))) for row in rows]
    left = min((row[0]-1)*T+row[1] for row in zeros)
    right = max((row[0]-1)*T+row[2] for row in zeros)
    edge = max(row[4] for row in zeros)
    if not 0 < edge < X:
        misses.append("hull outside chart")
    size = F(176*edge, 7*X)
    t0, t1 = F(left, 8*T), F(right, 8*T)
    print("remaining box", t0, t1, "absolute position at most", size)
    if not (0 < t0 < t1 < 6 and t1-t0 < F(1, 32) and size < F(1, 1024)):
        misses.append("hull size")
    if not t0*TIME <= bracket[0] <= bracket[1] <= t1*TIME:
        misses.append("root bracket outside hull")
    output = []
    lower_t, lower_x, cross_x, cross_t, height = [], [], [], [], []
    for row, (field, moment) in zip(rows, axis):
        n, yi, ki, _, _, d, c, h, _, _ = row
        start = (n-1)*T
        i, j = max(0, left-start), min(T, right-start)
        extra = (0, 0, 0, 0, 0)
        if i < j:
            v = i+j
            dt = 64*sum(a*field[a]*v**(a-1)*(2*T)**(P+1-a) for a in range(1, P+1))
            dx = sum(moment[a]*v**a*(2*T)**(P-a) for a in range(P+1))
            extra = i, j, edge, dt, dx
            half = F(j-i, 16*T)
            y, k = F(yi, GRID), F(ki, GRID)
            height.append(y)
            lower_t.append(-F(dt, SLOPE)-(64*half*d+size*c)/S-k-y/4)
            lower_x.append(F(dx, SLOPE)-(half*c+size*h/64)/S-k)
            cross_x.append(size*h/(64*S)+k)
            cross_t.append(size*c/S+k+y/4)
        output.append((*row, *extra, *(bracket if n == 1 else (0, 0))))
    p, q = min(lower_t), min(lower_x)
    a, b = max(cross_x), max(cross_t)
    determinant = p*q-a*b
    print("lower slopes and upper cross derivatives", p, q, a, b)
    if p <= F(1, 100) or q <= F(1, 5):
        misses.append("slope margin")
    if min(p, q, determinant) <= 0:
        misses.append("injectivity unresolved")
    else:
        multiplier = max(height)/determinant
        dt, dx = multiplier*(q+a), multiplier*(p+b)
        print("additional time and position allowances", dt, dx)
        if 2*dt+F(bracket[1]-bracket[0], TIME) >= F(1, 10**10):
            misses.append("time width")
        if 2*dx >= F(1, 10**10):
            misses.append("position width")
    return output


def write(name, fields, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    steps, ends, series = inputs()
    misses = []
    estimates = errors(steps, misses)
    endpoints(ends, estimates[-1][0], series)
    rows, boxes, axis = [], [], []
    field, speed = series.launch()
    for n, (w, _, _) in enumerate(series.steps(), 1):
        assert w[0] == field and w[1] == speed
        assert len(w) == P+1 and all(len(row) == 2*M+1 for row in w)
        assert all(type(x) is int and abs(x) <= 2*S for row in w for x in row)
        assert sum(sum(map(abs, row)) for row in w[1:]) == steps[n-1][2]
        field = list(map(sum, zip(*w)))
        speed = [sum(i*x for i, x in enumerate(col)) for col in zip(*w)]
        if n in (48, 160):
            assert list(zip(field, speed)) == [(x, v//8) for j, _, x, v in ends if j == n]
            assert all(v % 8 == 0 for j, _, _, v in ends if j == n)
        axis.append(([sum(row) for row in w],
                     [sum(m*x for m, x in enumerate(row, -M)) for row in w]))
        factors = weights(w)
        y, k = estimates[n-1]
        leaves = cover(n, w, y, factors[0], factors[1])
        boxes.extend(leaves)
        rows.append((n, y, k, *factors, len(leaves), sum(1-leaf[-1] for leaf in leaves)))
        if n % 20 == 0:
            print("399 covered", n, "of 160 steps using", len(boxes), "leaves", flush=True)
    assert len(rows) == 160
    if len(boxes) >= 50000:
        misses.append("cover size")
    complete = fill_hull(rows, boxes, axis, misses)
    write("boxes.csv", "n i j l r real40 imag40 clear", boxes)
    write("errors.csv", "n y96 k96 b a d c h leaves unresolved start stop edge dt dx lo48 hi48",
          complete)
    print("399 unresolved leaves", sum(row[9] for row in rows))
    print("misses", misses)


if __name__ == "__main__":
    main()
