"""425. Prepare each kernel once and predict the output powers."""
import csv
from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
PRIMES = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
          43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97}
OLD = {4: ((11, 19), (7, 18)), 7: ((29, 22), (14, 20)),
       8: ((37, 23), (15, 20)), 10: ((57, 24), (21, 21))}
EPS = F(1, 1024)
GRID = 1 << 160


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
    assert p <= 26*n*n and g >= 40*j
    return h, p, g


def log_ceiling(n):
    power = (n-1).bit_length()
    assert 2**(power-1) < n <= 2**power
    return power


def degrees(scale, w):
    def passes(k):
        return 2*(scale-24)**k <= scale**k

    lo, hi = 0, 1
    while not passes(hi):
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    assert passes(hi) and not passes(hi-1)
    targets = [hi]
    a, b, m = F(1), w, 1
    for goal in (2, 4):
        while b < goal:
            a, b = b, 2*w*b-a
            m += 1
        assert a < goal <= b
        targets.append(m)
    j2, j4 = map(log_ceiling, targets[1:])
    assert j2 <= j4 <= j2+1
    return targets


def steps(recipe, degree, w):
    h = log_ceiling(degree)-(recipe == 2)
    if recipe == 0:
        return F(1), [F(0)]*h, F(0)
    t = w
    coeff = []
    for _ in range(h):
        t = 2*t*t-1
        coeff.append(1/t)
    assert t < 7
    shift = F(0)
    if recipe == 2:
        shift = 1/(2*t*t)
        assert t < 4 <= 2*t*t-1
        assert 1/(1-shift) == 1+1/(2*t*t-1) <= F(5, 4)
        assert h+2 == 1+log_ceiling(degree)
    else:
        assert t >= 2 and h+2 == 1+log_ceiling(2*degree)
        assert h+1 == 1+log_ceiling(degree)
    return (w+1)/w, coeff, shift


def enclose(x):
    return floor(GRID*x), ceil(GRID*x)


def floor9(lo, hi, denominator=GRID):
    value = lo*10**9//denominator
    assert lo <= hi and hi*10**9//denominator == value
    return value


def square(box):
    lo, hi = box
    assert 0 <= lo <= hi <= GRID
    return lo*lo//GRID, -(-hi*hi//GRID)


def gains(shell, scale, c, coeff, shift):
    def multiplier(k):
        gain = 1-c*F(k, scale)
        assert abs(gain) <= 1
        if c == 1:
            # Here r is nonnegative and decreases in the reference gain.
            box = enclose(gain)
            for _ in range(len(coeff)+1):
                box = square(box)
            return box
        for t in coeff:
            gain = (1+t)*gain*gain-t
            assert abs(gain) <= 1
        r = (gain*gain-shift)/(1-shift)
        assert abs(r) <= 1
        return enclose(abs(r))

    values = {k: multiplier(k) for k in set(shell)}
    assert values[0] == (GRID, GRID)
    assert all(values[k][1] <= values[24][1] <= GRID//4
               for k in values if k >= 24)
    assert shell[1] == 24
    return floor9(*values[24]), [square(values[k]) for k in shell]


def precision(c, coeff):
    growth = (2 if c == 1 else 4)**len(coeff)

    def budget(gamma):
        lo, hi = enclose(c*gamma)
        for t in coeff:
            def next_error(v):
                x = F(v, GRID)
                return GRID*((1+t)*(2*x+x*x)+gamma)

            lo, hi = floor(next_error(lo)), ceil(next_error(hi))
        e = lo, hi
        v = floor(lo+GRID*gamma), ceil(hi+GRID*gamma)
        assert 0 <= lo <= hi <= v[1] and v[0]*7 >= GRID*growth*gamma
        # Every intermediate bound is no larger than E_h.
        if v[1] <= GRID*EPS/2:
            assert hi <= GRID*EPS/2
        else:
            assert v[0] > GRID*EPS/2
        return e, v

    assert budget(EPS/(10*growth))[1][1] <= GRID*EPS/2
    b = log_ceiling(10240*growth)
    while budget(F(2, 2**b))[1][1] <= GRID*EPS/2:
        b -= 1
    e, v = budget(F(1, 2**b))
    twice = budget(F(2, 2**b))[1]
    assert v[1] <= GRID*EPS/2 < twice[0]
    return b, floor9(*e), floor9(*v), floor9(*twice)


def pulse(j):
    a = F(1, 3)
    peak = (1-a*a)/(1-a**j)
    power = [(peak*a**l-a*(l == j-1))**2 for l in range(j)]
    assert sum(power) == 1
    assert power[0] > F(635, 1000)**2
    assert max(power[1:]) < F(501, 1000)**2
    return [enclose(v*v) for v in power]


def reports(signal, gains):
    c, a = F(635, 1000), F(501, 1000)**2
    for s in (0, a, 2*a, 1-c*c):
        k = s//a
        bound = F(1, 16)*(1-s)**2+k*a*a+(s-k*a)**2
        assert bound < F(146, 1000)
    assert c**4 > F(1625, 10000)
    r = 2*EPS+F(5, 4)*(EPS+EPS**2/4)
    error = EPS+2*r+r*r
    assert error < F(8, 1000)

    def decide(n, lo, hi, den):
        if n in PRIMES:
            assert lo > F(1625, 10000)*den
            assert lo > (F(154, 1000)+error)*den
        else:
            assert hi < F(146, 1000)*den
            assert hi < (F(154, 1000)-error)*den

    j = len(signal)
    primes, others = [], []
    for n in range(1, j//4+1):
        decide(n, *gains[n], GRID)
        lo, hi = (sum(g[side]*signal[(k-n) % j][side] for k, g in enumerate(gains))
                  for side in (0, 1))
        decide(n, lo, hi, GRID**2)
        (primes if n in PRIMES else others).append(floor9(lo, hi, GRID**2))
    return min(primes), max(others)


def costs(n, j, h, old):
    first = 2*j+(h+2)*j*j
    later = 2*j*j
    previous = 2*j+(old+1)*j*j
    bank = j*n
    assert later == 8*bank
    jobs = h//(old-1)+1

    def saving(b):
        return first+(b-1)*later < previous+(b-1)*(previous-2*j)

    assert saving(jobs) and (jobs == 1 or not saving(jobs-1))
    return first, later, previous, bank, jobs


def save(name, columns, rows):
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    kernels, errors = [], []
    for size, control in OLD.items():
        shell, p, g = reference(size)
        n, j = size**2, len(shell)
        signal = pulse(j)
        for mode, scale in enumerate((p, g)):
            w = F(scale+24, scale-24)
            targets = degrees(scale, w)
            old, bits = control[mode]
            assert targets[1] == old and F(p, scale) <= F(13*j, 320)
            for recipe, degree in enumerate(targets):
                c, coeff, shift = steps(recipe, degree, w)
                h = len(coeff)
                peak = j-c*F(p, scale)
                assert peak > F(9*j, 10)
                maximum, output = gains(shell, scale, c, coeff, shift)
                key = size, mode, recipe
                kernels.append((*key, n, j, scale, degree, h, 2**(h+1), h+2,
                                peak, maximum, *costs(n, j, h, old)))
                b, *bounds = precision(c, coeff)
                errors.append((*key, b, bits, *bounds, *reports(signal, output)))
    assert len(kernels) == len(errors) == 24
    save("kernels.csv", "M mode recipe N J H target h degree convolutions peak "
         "nonprime9 first later sequential bank jobs", kernels)
    save("errors.csv", "M mode recipe bits old_bits E9 V9 twice9 prime9 nonprime9", errors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
