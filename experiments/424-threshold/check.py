"""424. Check the speed thresholds by summing the two sampled extremizers."""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path


BASE = Path(__file__).resolve().parent
PRIOR = [(4, 7, 115183302651, 115318972998), (7, 14, 115362134120, 115376646292),
         (8, 15, 115370986841, 115379494967), (10, 21, 115378391979, 115381877372)]
UNIT = 10**15
SCALE = 10**36


def read(name, columns, count, fraction=False):
    with (BASE/name).open(newline="") as stream:
        header, *data = csv.reader(stream)
    assert header == columns.split() and len(data) == count
    for row in data:
        values = tuple(F(x) if fraction and i == 2 else int(x) for i, x in enumerate(row))
        assert len(values) == len(header) and row == list(map(str, values))
        yield values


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


def polynomial(x, m, with_sum=False):
    (a, b), (c, d) = power([[2*x, -1], [1, 0]], m)
    value = F(a+d, 2)
    if with_sum:
        assert x > 1
        return value, (a-c-1)/(2*(x-1))
    return value


def pi_interval():
    lo, hi = F(0), F(0)
    for n in (2, 3):
        total = sum(F(4*(-1)**i, n**(2*i+1)*(2*i+1)) for i in range(128))
        lo += total
        hi += total+F(4, n**257*257)
    scale = SCALE
    pi = F(lo*scale//1, scale), F(-(-hi*scale//1), scale)
    assert F(157, 50) < pi[0] < pi[1] < F(22, 7)
    return pi


PI = pi_interval()
PI_LO, PI_HI = (int(p*SCALE) for p in PI)


def series(a, terms):
    # Return SCALE * the sine partial sum at a/SCALE as numerator/denominator.
    den = 1
    num = (-1)**(terms-1)
    x = a*a
    for k in range(terms-2, -1, -1):
        den *= SCALE*SCALE*(2*k+2)*(2*k+3)
        num = x*num+(-den if k % 2 else den)
    return a*num, den


@lru_cache(maxsize=65536)
def quadrant(t):
    if t == 0:
        return 0, 0
    if t == F(1, 4):
        return SCALE, SCALE
    a = 2*PI_LO*t//1
    b = -(-2*PI_HI*t//1)
    assert 0 < a <= b and 2*b < PI_LO
    x, y = series(a, 24)
    u, v = series(b, 25)
    return x//y, -(-u//v)


def sin_turn(t):
    t %= 1
    near = min(t, 1-t)
    lo, hi = quadrant(min(near, F(1, 2)-near))
    if t > F(1, 2):
        return -hi, -lo
    return lo, hi


def cos_turn(t):
    return sin_turn(t+F(1, 4))


def phase(j, d, triangle, offset):
    q = 1+j//(1+d)
    for i in range(j):
        if triangle:
            yield d*F(4*min(i, j-i)-j, 4*j)-F(offset*i, j)
        else:
            g = F(1, 2)+F(2*i-q+1, 2*j)*(1+d) if i < q else 1
            yield F((1-offset)*i, j)-g


def mean(j, d, triangle, offset, imag=False):
    func = sin_turn if imag else cos_turn
    values = (func(t) for t in phase(j, d, triangle, offset))
    low, high = map(sum, zip(*values))
    return F(low, SCALE*j), F(high, SCALE*j)


def samples(j, d):
    center = mean(j, d, True, 0)
    ramp = mean(j, d, False, 1)
    return center, ramp


def difference(center, ramp):
    return center[0]-ramp[1], center[1]-ramp[0]


def refine(j, stored):
    # Independent endpoint comparisons, then bisection to the finer scale.
    unit = UNIT*10**6

    def compare(k):
        d = F(k, unit)
        if j:
            low, high = difference(*samples(j, d))
        else:
            a, b = sin_turn(d/4)
            low = 2*a*(1+d)-PI_HI*d*d
            high = 2*b*(1+d)-PI_LO*d*d
        assert low > 0 or high < 0
        return low > 0

    left, right = stored*10**6, (stored+1)*10**6
    assert compare(left) and not compare(right)
    while left+1 != right:
        middle = (left+right)//2
        if compare(middle):
            left = middle
        else:
            right = middle
    return F(left, unit), F(right, unit)


def valid_floor(stored, enclosure, unit=UNIT):
    lo, hi = enclosure
    return stored <= lo*unit <= hi*unit < stored+1


def levels(row, source, test):
    size, j, star, cutoff, q, k, diff, a, b = row
    m, _, old_low, old_high = source
    test(m, "index", size == m and j == 4*m*m)
    test(m, "continuous", star//10000 == 115383530217)
    real = refine(0, star)
    sampled = refine(j, cutoff)
    deficit = difference(real, sampled)
    test(m, "deficit", valid_floor(diff, [j*j*v for v in deficit], 10**9))
    d, f = F(cutoff, UNIT), F(cutoff+1, UNIT)
    test(m, "interval", F(113, 100) < d < f < F(233, 200))
    test(m, "string length", (q-1)*(1+f) <= j < q*(1+d))
    test(m, "411 endpoints", (old_low+1)*10000 < cutoff and
         cutoff+1 < old_high*10000, True)

    # At the continuous root, W=D, so d(D'-W')=d/(1+d)^2 + D - cos.
    l, u = F(star, UNIT), F(star+1, UNIT)
    v, w = l/(1+l), u/(1+u)
    lower = (PI[0]*l)**2*l*v
    upper = (PI[1]*u)**2*u*w
    dl = 3*(l/(1+u)**2+v-F(cos_turn(l/4)[1], SCALE))
    du = 3*(u/(1+l)**2+w-F(cos_turn(u/4)[0], SCALE))
    assert 0 < dl <= du
    test(m, "coefficient", valid_floor(k, (lower/du, upper/dl), 10**9))
    # The residue columns deliberately retain the original coarse widths.
    x = (star-cutoff-1)*j**3-(k+1)*j*10**6
    y = (star-cutoff+1)*j**3-k*j*10**6
    test(m, "bracket", a*10**6 <= x < (a+1)*10**6 and
         (b-1)*10**6 < y <= b*10**6)
    test(m, "second order", all(25*10**8 < z and z+1 < 28*10**8 for z in (k, diff)), True)
    test(m, "third order", -5*10**9 < a <= b < 5*10**9, True)
    return d


def square_low(z):
    return 0 if z[0] <= 0 <= z[1] else min(t**2 for t in z)


def check_sides(j, d, center, ramp):
    for triangle, offset in ((True, 0), (False, 1)):
        a, b = mean(j, d, triangle, offset, True)
        assert a <= 0 <= b
    assert center[0]*1000 > 526
    assert F(1, 2) < ramp[0] <= ramp[1] < F(55, 100)
    power = {}
    for triangle, offsets in ((True, (-1, 1, 2)), (False, (-1, 0))):
        for l in offsets:
            lower = sum(square_low(mean(j, d, triangle, l, imag)) for imag in (True, False))
            power[triangle, l] = lower
    assert all(power[True, l] > F(52, 100)**2 for l in (-1, 1))
    assert power[True, 2] > F(246, 1000)**2
    sides = 1-center[0]**2-F(3, 4)*sum(power[True, l] for l in (-1, 1, 2))
    assert 0 < sides < F(273, 1000)
    left, middle = power[False, -1], power[False, 0]
    assert left > F(488, 1000)**2 and middle > F(58, 100)**2
    assert left+F(4, 25)*middle > F(291, 1000)
    assert left**2 > sides*F(38, 100)**2
    # At every wrapped distance at least two, check the bound at distance two.
    assert 100*sin_turn(d/(2*j))[1] < 38*sin_turn((d+2)/(2*j))[0]


def binary_power(base, exponent, upper):
    def rounded(z):
        return -(-z//1) if upper else z//1

    r = SCALE
    a = rounded(SCALE*base)
    while exponent:
        if exponent % 2:
            r = rounded(F(r*a, SCALE))
        exponent //= 2
        if exponent:
            a = rounded(F(a*a, SCALE))
    return F(r, SCALE)


def first_stop(center, ramp, step):
    low = (center[0]+ramp[0])/2
    high = (center[1]+ramp[1])/2
    assert ramp[1] < low and 1/low**2+1 < 9
    for i in range(step):
        p = 2**(i+1)
        main = binary_power(center[1]/low, p, True)
        tail = binary_power(F(19, 50)/low, p-2, True)
        assert main+F(273, 1000)*tail/low**2 < 9
    assert binary_power(center[0]/high, 2**(step+1), False) > 9


def error(j, m, bits):
    t = next(i for i in range(1, 32) if (1 << i) >= j)
    a = next(i for i in range(1, 32) if (1 << i) >= t)
    g = 8*j*min(2+(t+1)//2, 6+16*a)
    w = 1+F(48, g-24)
    scale = polynomial(w, m)
    assert polynomial(w, m-1) < 2 <= scale < F(5, 2)
    eps = F(1, 2**bits)
    value, total = polynomial(w+(w+1)*eps, m, True)
    return (value+eps*total)/scale-1


def turns(row, source, case, setting, last, test):
    m, degree = source[:2]
    j = 4*m*m
    idx = m, case
    _, _, d, c, b, gap, lower, s, step, pos, joint, extra, k, total, cost = row
    test(idx, "inputs", row[:3] == (*idx, setting))
    center, ramp = samples(j, d)
    lo, hi = difference(center, ramp)
    assert 0 < lo <= hi < 1
    check_sides(j, d, center, ramp)
    test(idx, "amplitudes", valid_floor(c, center) and valid_floor(b, ramp)
         and valid_floor(gap, (lo, hi)))
    test(idx, "lower", lower >= 0 and 123*lo*2**(lower+1) > 1 and
         (not lower or 123*hi*2**lower <= 1))
    test(idx, "sufficient", s >= 1 and hi*2**(s-1) < 24 <= lo*2**s)
    assert 0 <= step <= s
    first_stop(center, ramp, step)
    test(idx, "bits", min(pos, joint, extra) > 0 and
         hi*2**(pos-1) < 128*(m*m+2) <= lo*2**pos and
         hi*2**(extra-1) < 8 <= lo*2**extra)
    test(idx, "joint", 16*error(j, degree, joint) <= lo <= hi <
         16*error(j, degree, joint-1))
    test(idx, "operations", k == degree and total == degree+s and cost == j*(2+j*total))
    test(idx, "depth", 0 <= s-lower <= 13, True)
    test(idx, "stop", 3 <= s-step <= 5, True)
    bits = pos, joint, extra
    if last is not None:
        for i, (old, new) in enumerate(zip(last, bits)):
            test(idx, "growing bits "+str(i), old < new, True)
    if case == 3:
        test(idx, "last precision", extra > 25, True)
    if idx == (10, 1):
        test(idx, "steps through 100", s <= 15, True)
        test(idx, "cost through 100", cost < 6_000_000, True)
    if idx == (10, 3):
        test(idx, "last steps", s > 35, True)
        test(idx, "last cost", cost > 9_000_000, True)
    return bits


def replay(test, details):
    cutoffs = read("levels.csv", "M J continuous15 sampled15 q K9 deficit9 lower9 upper9", 4)
    schedules = read("turns.csv", "M case d C15 B15 gap15 lower steps first position_bits "
                     "joint_bits extra_bits degree total products", 16, True)
    for source in PRIOR:
        j = 4*source[0]**2
        level = next(cutoffs)
        f = levels(level, source, test)
        if details:
            print(*level)
        last = None
        for case, d in enumerate((F(113, 100), F(115, 100), f-F(1, j**2), f-F(1, j**4))):
            row = next(schedules)
            last = turns(row, source, case, d, last, test)
            if details:
                print(*row)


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
    print("424 verified four speed levels and sixteen power schedules.")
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
