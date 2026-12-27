"""425. Replay the degree, power and accuracy checks independently."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


BASE = Path(__file__).resolve().parent
COUNTS = range(2, 101)
PRIMES = set(COUNTS)-{a*b for a in COUNTS for b in COUNTS}
CONTROL = ((4, 11, 7, 19, 18), (7, 29, 14, 22, 20),
           (8, 37, 15, 23, 20), (10, 57, 21, 24, 21))
SCALE = 10**42


def read(name, columns):
    with (BASE/name).open(newline="") as stream:
        header, *data = csv.reader(stream)
    assert header == columns.split() and len(data) == 24
    for row in data:
        assert len(row) == len(header)
        values = tuple((F if key == "peak" else int)(field)
                       for key, field in zip(header, row))
        assert row == list(map(str, values))
        yield values


def square(poly):
    out = [0]*(len(poly)*2-1)
    for a, x in enumerate(poly):
        for b, y in enumerate(poly):
            out[a+b] += x*y
    return out


def log_ceiling(n):
    exponent = 1
    while 2**exponent < n:
        exponent += 1
    assert 2**(exponent-1) < n <= 2**exponent
    return exponent


def prepare(m):
    n = m*m
    j = 4*n
    poly = [0]*(n+1)
    for a in range(-m, m+1):
        poly[a*a] += 1
    h = square(square(poly))
    length = 1+(n-1)//2
    for a in range(length):
        for b in range(length-a):
            h[2*(a+b)+1] -= 16
    h[1] += 32
    h[2] -= 24
    last = h.pop()
    h[0] += last
    assert len(h) == j and last == 16 and h[0] == 17 and h[1] == h[4] == 24
    t = log_ceiling(j)
    g = 8*j*min(2+(t+1)//2, 6+16*log_ceiling(t))
    p = sum(h)
    assert p == (2*m+1)**4-8*length*(length+1)+8
    assert 0 <= min(h) and max(h) <= min(p, g) and min(p, g) >= 2560
    return h, (p, g)


def multiply(a, b):
    columns = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in a]


def power(a, m):
    assert m >= 0
    indices = range(len(a))
    result = [[int(i == j) for j in indices] for i in indices]
    while m:
        if m % 2:
            result = multiply(result, a)
        m //= 2
        if m:
            a = multiply(a, a)
    return result


def polynomial(x, m):
    (a, b), (c, d) = power([[2*x, -1], [1, 0]], m)
    return F(a+d, 2)


def interval(x):
    return x*SCALE//1, -(-x*SCALE//1)


def smooth(j):
    a = F(1, 3)
    rhs = [1]+[0]*(j-2)+[-a]
    slope, offset = F(1), F(0)
    for r in rhs:
        slope, offset = a*slope, a*offset+r
    y = offset/(1-slope)
    spectrum = []
    for r in rhs:
        y = a*y+r
        spectrum.append(y)
    assert sum(z*z for z in spectrum) == 1
    assert all(spectrum[k]-a*spectrum[k-1] == r for k, r in enumerate(rhs))
    return [interval(z*z) for z in spectrum]


def degree_cost(case, row, p, scale, old, test):
    size, mode, recipe = case
    n, j, _, target, h, degree, cost, peak, _, first, later, prior, bank, jobs = row[3:]
    test(case, "size", row[:6] == (*case, size*size, 4*size*size, scale))
    w = 1+F(48, scale-24)
    if recipe:
        goal = 2*recipe
        ok = polynomial(w, target-1) < goal <= polynomial(w, target)
        if recipe == 1:
            test(case, "421 degree", target == old)
        else:
            test(case, "two goals", 0 <= log_ceiling(target)-log_ceiling(old) <= 1)
    else:
        ok = (2*(scale-24)**target <= scale**target and
              2*(scale-24)**(target-1) > scale**(target-1))
    test(case, "degree", ok)
    power_index = log_ceiling(target)
    test(case, "steps", h == power_index-(recipe == 2) and
         degree == 2**(h+1) and cost == h+2)
    if recipe == 1:
        test(case, "linear cost", h+1 == 1+log_ceiling(old))
        test(case, "square cost", cost == 1+log_ceiling(2*old))
    if recipe == 2:
        test(case, "direct cost", cost == 1+log_ceiling(target))

    # Use t_i from matrix powers, independently of the kernel products.
    c = F(2*scale, scale+24) if recipe else F(1)
    t = [polynomial(w, 2**i) for i in range(h+2)] if recipe else []
    if recipe:
        test(case, "normalization", 1 <= t[h] < 7)
    if recipe == 2:
        factor = 2*t[h]**2/(2*t[h]**2-1)
        test(case, "shift", t[h] < 4 <= t[h+1] and
             factor == 1+1/t[h+1] <= F(5, 4))
    test(case, "peak", 320*p <= 13*j*scale and
         peak == j-c*p/scale and 10*peak > 9*j)
    test(case, "costs", bank == n*j and later == 8*bank == 2*j*j and
         first == 2*j+h*j*j+later and prior == 2*j+(old+1)*j*j)
    test(case, "jobs", jobs >= 1 and (jobs-1)*(old-1) <= h < jobs*(old-1))
    return h, c, t


def floor9(lo, hi, denominator):
    value = 10**9*lo//denominator
    assert 0 <= lo <= hi and 10**9*hi < (value+1)*denominator
    return value


def accuracy(case, row, old_bits, h, c, t, test):
    b, old, kernel, final, twice = row[3:8]
    test(case, "error key", row[:3] == case and b > 0 and old == old_bits)
    growth = 2**(2*h if t else h)

    def measure(gamma, passing):
        lo, hi = interval(1+c*gamma)
        largest = hi
        for i in range(1, h+1):
            a = 1/t[i] if t else F(0)
            # Direct gain on the steady wave with errors of one sign.
            lower = (1+a)*F(lo, SCALE)**2-a+gamma
            upper = (1+a)*F(hi, SCALE)**2-a+gamma
            lo, hi = interval(lower)[0], interval(upper)[1]
            assert SCALE <= lo <= hi
            largest = max(largest, hi)
        e = lo-SCALE, hi-SCALE
        v = e[0]+interval(gamma)[0], e[1]+interval(gamma)[1]
        test(case, "lower bound", 7*v[0] >= growth*SCALE*gamma)
        if passing:
            test(case, "within budget", 2048*v[1] <= SCALE)
            test(case, "prefix", 2048*(largest-SCALE) <= SCALE)
        else:
            test(case, "outside budget", 2048*v[0] > SCALE)
        return e, v

    e, v = measure(F(1, 2**b), True)
    _, u = measure(F(2, 2**b), False)
    measure(F(1, 10240*growth), True)
    test(case, "stored errors", (kernel, final, twice) ==
         tuple(floor9(*box, SCALE) for box in (e, v, u)))
    test(case, "old budget", abs(b-old_bits) <= 2, True)


def gains(case, row, shell, scale, h, t, test):
    degree = 2**(h+1)
    if t:
        def ratio(k):
            x = F(scale+24-2*k, scale-24)
            assert -1 <= x <= t[0]
            # Check the entire chain including the last normalized value.
            values = [polynomial(x, 2**i)/den for i, den in enumerate(t)]
            assert all(abs(g) <= 1 for g in values)
            gain = values[h]**2 if case[2] == 1 else values[h+1]
            return gain.numerator, gain.denominator
    else:
        denominator = scale**degree

        def ratio(k):
            # All earlier powers of this base are in [0,1].
            assert 0 <= scale-k <= scale
            return (scale-k)**degree, denominator

    pairs = {k: ratio(k) for k in set(shell)}
    maximum, divisor = pairs[24]
    assert maximum > 0 and 4*maximum <= divisor
    test(case, "nonprime floor", row[11] == 10**9*maximum//divisor)
    boxed = {}
    for k, (num, den) in pairs.items():
        if k == 0:
            assert num == den
        if k >= 24:
            if divisor == den:
                assert abs(num) <= maximum
            else:
                assert abs(num)*divisor <= maximum*den
        lo, rem = divmod(abs(num)*SCALE, den)
        hi = lo+(rem != 0)
        boxed[k] = lo**2, hi**2
    return [boxed[k] for k in shell]


def allowance(test):
    cap = 501**2
    for i, side in enumerate((0, cap, 2*cap, 10**6-635**2)):
        full = min(i, 2)
        value = (10**6-side)**2+16*(full*cap**2+(side-full*cap)**2)
        test(i, "endpoint", value < 16*146*10**9)
    test(0, "minimum", 635**4 > 1625*10**8)
    eps = F(1, 1024)
    bound = 2*eps+F(5, 4)*((1+eps/2)**2-1)
    allowance = (1+bound)**2-1+eps
    test(0, "allowance", allowance < F(1, 125))
    return allowance


def readings(case, row, shell, gain, base, err, test):
    prime, nonprime = [], []
    for n in range(1, len(base)//4+1):
        def correct(lo, hi, unit):
            if n in PRIMES:
                return 80*lo > 13*unit and lo > (F(77, 500)+err)*unit
            return 500*hi < 73*unit and hi < (F(77, 500)-err)*unit

        label = shell[n] == 0 if n in PRIMES else shell[n] >= 24
        test((*case, n), "steady", label and correct(*gain[n], SCALE**2))
        lo, hi = 0, 0
        for (x, y), (a, b) in zip(gain[n:]+gain[:n], base):
            lo += x*a*a
            hi += y*b*b
        test((*case, n), "pulse", correct(lo, hi, SCALE**4))
        values = prime if n in PRIMES else nonprime
        values.append(floor9(lo, hi, SCALE**4))

    test(case, "stored powers", row[8:] == (min(prime), max(nonprime)))
    test(case, "prime power", min(prime) > 600_000_000, True)
    test(case, "nonprime power", max(nonprime) < 90_000_000, True)


def replay(test, details):
    kernels = read("kernels.csv", "M mode recipe N J H target h degree convolutions "
                   "peak nonprime9 first later sequential bank jobs")
    errors = read("errors.csv", "M mode recipe bits old_bits E9 V9 twice9 prime9 nonprime9")
    err = allowance(test)
    saved = [set(), set()]
    for size, m0, m1, b0, b1 in CONTROL:
        shell, scales = prepare(size)
        base = smooth(len(shell))
        test(size, "center", 10**6*base[0][0] > 635**2*SCALE)
        test(size, "sides", 10**6*max(y for _, y in base[1:]) < 501**2*SCALE)
        for mode, scale in enumerate(scales):
            case = size, mode
            steps, bits = [], []
            for recipe in range(3):
                key = (*case, recipe)
                row, budget = next(kernels), next(errors)
                h, c, t = degree_cost(key, row, scales[0], scale, (m0, m1)[mode], test)
                accuracy(key, budget, (b0, b1)[mode], h, c, t, test)
                gain = gains(key, row, shell, scale, h, t, test)
                readings(key, budget, shell, gain, base, err, test)
                test(key, "saving", row[-1] <= (2 if recipe == 0 else 1), True)
                steps.append(h+2)
                bits.append(budget[3])
                if mode:
                    test(key, "fewer convolutions", steps[-1] < original[recipe], True)
                    test(key, "fewer bits", bits[-1] < original_bits[recipe], True)
                if details:
                    print(*row)
                    print(*budget)
            if not mode:
                original, original_bits = steps, bits
            saved[mode].add(steps[1]-steps[2])
            test(case, "control cost", steps[0] >= steps[1]+3, True)
            test(case, "control bits", bits[0] >= bits[2], True)
            if size == 10 and mode:
                test(case, "shift cost", steps[2] == 6, True)
                test(case, "square cost", steps[1] == 7, True)
                test(case, "shift products", row[12] < 1_000_000, True)
    for mode, values in enumerate(saved):
        test(mode, "shift saves one", 1 in values, True)
        test(mode, "shift saves none", 0 in values, True)


def check(details):
    hits, misses, unresolved = 0, [], []

    def test(case, name, ok, forecast=False):
        nonlocal hits
        if ok:
            hits += 1
        elif forecast:
            misses.append((case, name))
        else:
            unresolved.append((case, name))

    replay(test, details)
    print("425 checked 24 kernels, 24 budgets and 1,374 distorted inputs.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(unresolved), unresolved)
    if unresolved:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
