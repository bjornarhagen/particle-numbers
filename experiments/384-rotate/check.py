"""384. Independently check the rotation bounds and all stored costs."""
import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import ceil
from pathlib import Path


BASE = Path(__file__).resolve().parent


def identities():
    # After clearing powers, the numerator identities have degree below nine.
    for m, t in product(range(9), range(1, 10)):
        a = 2*m+3
        y = a*a+t
        log_slope = -Q(a, 2*y)
        curvature = log_slope**2+Q(a, 2*y*y)
        assert 4*((m+1)*log_slope+t*curvature) == Q(a*(3*t-(a-1)*a*a), y*y)
        assert Q(-2, y)+Q(8*t, y*y) == Q(6*t-2*a*a, y*y)
        assert Q(a-1, a)+Q(2, a*a) < 1
        # P_a divided into both Laplacians via logarithmic derivatives.
        radial = Q(-6, y)+Q(15*t, y*y)
        slope = Q(1, a)-Q(3*a, y)
        assert radial+slope*slope-Q(1, a*a)-Q(3, y)+Q(6*a*a, y*y) == 0
        value = Q(6, 100+t)-Q(15*t, (100+t)**2)
        assert value*(100+t)**2 == 600*(1-Q(3*t, 200))
        x = Q(t, 11)
        assert (a-1)*(1+x)**2-(3*x-(a-1)) == (a-1)*(2+x*x)+(2*a-5)*x
        assert (a-1)*(1+x)**2+(3*x-(a-1)) == (a-1)*x*x+(2*a+1)*x
        assert 2*(1+x)**2-(6*x-2) == 2*(x-Q(1, 2))**2+Q(7, 2)
        assert 2*(1+x)**2+(6*x-2) == 2*x*(x+5)
        assert (1+x)**3-(1-3*x/2)**2 == x*(6+3*x/4+x*x)
        x, A = Q(t, 100), Q(m+1, 7)
        y0 = 1-3*x/2
        numerator = x*(A-x)*y0*y0
        prime = (A-2*x)*y0*y0-3*x*(A-x)*y0
        test = 1-x/(A-x)-3*x/y0-7*x/(1+x)
        assert 4*((1+x)*prime-7*numerator) == (2-3*x)*(
            A*(2-21*x+12*x*x)-x*(4-22*x+9*x*x))
        assert test == x*prime/numerator-7*x/(1+x)
    assert (21**2-345) == 4*2*12
    assert 3*(1+Q(3, 4))-7*Q(3, 4) == 0 and 1-Q(2, 3)-1 < 0
    assert 9*Q(3, 4)**3/4/Q(7, 4)**7 < Q(1, 10)*Q(17, 20)**2/Q(11, 10)**7
    assert 1+1+Q(1, 2)+Q(1, 6)+Q(1, 24)/(1-Q(1, 5)) < Q(11, 4)
    exponent = Q(3, 8)/4-Q(3, 4)/16
    assert Q(1, 135) <= exponent*(Q(1, 6)-Q(1, 120))
    assert Q(1, 144) <= exponent*Q(3, 20)
    assert Q(19, 120)-Q(1, 24*16) >= Q(3, 20)
    assert 3**5 < 4**4 and Q(1, 125) == Q(1, 25)/5
    assert 22**2 < 10*7**2 and 1+Q(10, 12) < 2


def centered():
    def bit(m, angle, phase):
        value = (m*angle-phase) % 2
        assert value in (0, 1)
        return int(value)

    for limit in range(1, 129):
        width = 1
        while 2**width < 2*limit+1:
            width += 1
        answers = {}
        for m in range(-limit, limit+1):
            history = ""
            for j in range(width):
                a = Q(1, 2**j)
                offset = int(history or "0", 2)*a
                history = str(bit(m, a, offset))+history
            value = int(history, 2)
            choices = [v for v in [value-2**width, value] if -limit <= v <= limit]
            assert choices == [m]
            answers[history] = m
        assert len(answers) == 2*limit+1
        assert sum(bit(m, 1, 0) == m for m in answers.values()) == 2
    for m in (-4, -3, 3, 4):
        assert abs(m) == 4-bit(m, 1, 0)
    for m in (-1, 1):
        assert m == 1-2*bit(m, Q(1, 2), Q(1, 2))


class Uncertain(Exception):
    pass


def first(predicate):
    a, b = 0, 1
    while not predicate(b):
        a, b = b, 2*b
    while b-a > 1:
        mid = (a+b)//2
        if predicate(mid):
            b = mid
        else:
            a = mid
    assert not predicate(b-1) and predicate(b)
    return b


def sqrt_box(lo, hi):
    end = first(lambda k: k*k >= hi*S*S)
    before = first(lambda k: k*k > lo*S*S)-1
    return Q(before, S), Q(end, S)


def below(x, y):
    if not isinstance(x, tuple):
        x = (x, x)
    if not isinstance(y, tuple):
        y = (y, y)
    if x[1] < y[0]:
        return True
    if x[0] >= y[1]:
        return False
    raise Uncertain("comparison")


def square_c(a, b):
    assert 0 < a <= b < Q(2, 3)
    return (1-3*b/2)**2/(1+b)**7, (1-3*a/2)**2/(1+a)**7


def solve(A):
    def positive(t):
        x = A*t
        v = 1-3*x/2
        return (1-2*t)*v*(1+x)-x*(1-t)*(3*(1+x)+7*v)

    a, b = 0, ceil(min(Q(1, 2), 1/(6*A))*S)
    assert positive(Q(a, S)) > 0 > positive(Q(b, S))
    while b-a > 1:
        mid = (a+b)//2
        if positive(Q(mid, S)) > 0:
            a = mid
        else:
            b = mid
    if positive(Q(b, S)) == 0:
        a = b
    a, b = Q(a, S), Q(b, S)
    x = a*A, b*A
    c, d = square_c(*x)
    H = 4*a*(1-a)*c, 4*b*(1-b)*d
    score = tuple((1+t)/2 for t in sqrt_box(*H))
    return x, (a, b), H, score


@cache
def reduced(x):
    assert 1 <= x <= 2
    p, q = x.numerator-x.denominator, x.numerator
    lo = hi = 0
    u = v = S
    for k in range(1, N+1):
        u, v = u*p//q, -(-v*p//q)
        lo += u//k
        hi -= (-v)//k
    hi -= (-v*p)//((k+1)*(q-p))
    return lo, hi


@cache
def log(x):
    assert x >= 1
    shifts = 0
    x = Q(x)
    while x > 2:
        shifts += 1
        x /= 2
    return tuple(a+shifts*b for a, b in zip(reduced(x), reduced(Q(2))))


def steps(ratio, D2, M, rate):
    B = first(lambda n: 2**n >= 2*M+1)
    leaf = first(lambda n: ratio*2**n >= (ratio-1)*(2*M+1))
    pair = []
    for denominator in (4*(ratio-1), 4):
        a, b = log(Q(ratio**2, denominator))
        n = first(lambda n: n*rate[0] >= b)
        if (n-1)*rate[1] >= a:
            raise Uncertain("pair budget")
        pair.append(n)
    random = []
    for c in (135, 144):
        a, b = (c*max(max(1, D2)*u, v)
                for u, v in zip(log(1+4*ratio), log(4*M*ratio)))
        n = first(lambda n: n*S >= b)
        if (n-1)*S >= a:
            raise Uncertain("random menu")
        random.append(n)
    repeats = 0
    candidates = list(random)
    if D2 <= Q(1, 16):
        for bit in range(B):
            x = Q(4**bit)/(5*D2)
            required = (2**(bit+1)*ratio)**2
            k = first(lambda n: x**(2*n-1) >= required)
            repeats += 2*k-1
        candidates.append(repeats)
    if D2*ratio <= 1:
        candidates.append(B)
    lo, hi = max(leaf, pair[0]), min(candidates)
    assert 0 < lo <= hi and 0 < pair[0] <= pair[1]
    assert D2*ratio > 1 or hi <= B
    return [M, ratio, leaf, *pair, *random, B, repeats, lo, hi,
            int(D2*ratio <= 2), int(D2*ratio <= 4)]


def table(file, header, rows):
    with (BASE/file).open(encoding="ascii", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        assert next(reader) == header.split()
        result = [list(map(int, row)) for row in reader]
    assert len(result) == rows and all(len(r) == len(header.split()) for r in result)
    return result


def audit(angles, costs):
    tests = {}
    a, b = sqrt_box(Q(345), Q(345))
    x0, x1 = (21-b)/24, (21-a)/24
    lo, hi = square_c(x0, x1)
    constant = 100*x0*lo, 100*x1*hi
    tests["limiting contrast"] = below(Q(37, 10), constant) and below(constant, Q(93, 25))
    old = None
    first_half, crossing, flags = [], [], [[], []]
    for row, j in zip(angles, range(-8, 17), strict=True):
        assert row[0] == j
        d = Q(4)**j
        x, u, H, score = solve(d/25)
        scaled = d*H[0], d*H[1]
        Z = scaled if j >= 0 else ((1-H[1])/d, (1-H[0])/d)
        for col, (low, high) in enumerate((x, u, H, score, Z)):
            a, b = row[1+2*col:3+2*col]
            if not (a <= 10**12*low <= 10**12*high <= b):
                raise Uncertain(("stored enclosure", j, col))
            if not (b-1 < 10**12*low and 10**12*high < a+1):
                raise Uncertain(("adjacent endpoints", j, col))
        assert below(0, x) and below(x, Q(1, 6)) and below(0, u) and below(u, Q(1, 2))
        assert below(0, H) and not below(25/(25+d), H)
        assert below(Q(1, 2), score) and below(score, 1)
        if old:
            assert below(old[0], x) and below(u, old[1]) and below(H, old[2])
            assert below(old[3], scaled)
        old = x, u, H, scaled
        if below(H, Q(1, 2)):
            first_half.append(j)
        if j <= -4:
            tests["small offset", j] = below(Q(199, 1000), Z) and below(Z, Q(1, 5))
        if j >= 7:
            tests["large offset", j] = below(Q(37, 10), Z) and below(Z, Q(93, 25))

        rate = (log(1/(1-H[0]))[0], log(1/(1-H[1]))[1])
        assert rate[0] > 0
        for k, (M, r) in enumerate(product((1, 4, 2**32), (4, 100, 2**128))):
            i = 9*(j+8)+k
            current = costs[i]
            assert current == [j, *steps(r, d, M, rate)], (j, M, r)
            for earlier in (i-9, i-1 if k % 3 else -1):
                if earlier >= 0:
                    assert all(costs[earlier][l] <= current[l] for l in range(4, 8))
            if M == 2**32 and r == 100:
                if current[3] < current[4]:
                    crossing.append(j)
                for t in range(2):
                    if current[12+t]:
                        flags[t].append(j)
                if j >= 7:
                    tests["pair ratio", j] = Q(12, 5) < Q(current[5], current[4]) < Q(5, 2)
                    tests["menu ratio", j] = 970 < Q(current[7], current[4]) < 1010
    tests["first below half"] = first_half[:1] == [2]
    tests["first pair above leaf"] = crossing[:1] == [3]
    tests["parity"], tests["sign"] = (row[-1:] == [-3] for row in flags)
    return tests


def main(details):
    global N, S
    if not __debug__:
        raise SystemExit("Enable assertions.")
    identities()
    centered()
    angles = table("angles.csv", "j x_lo x_hi u_lo u_hi H_lo H_hi score_lo score_hi Z_lo Z_hi", 25)
    costs = table("budgets.csv",
                  "j M r leaf pair_lo pair_hi continuous finite B repeats lower upper parity sign", 225)
    for N in (176, 352, 704):
        S = 2**N
        reduced.cache_clear()
        log.cache_clear()
        try:
            tests = audit(angles, costs)
            break
        except Uncertain as why:
            print("Uncertain at", N, "bits", why)
    else:
        raise SystemExit("Unresolved interval checks.")
    if details:
        for row in costs:
            if row[1:3] == [2**32, 100]:
                print("D", Q(2)**row[0], "T", row[10:12], "pair", row[4:6], "finite", row[7])
    print("384 checked 128 centered ranges, 25 angles and 225 budgets at", N, "bits")
    print("Misses", [key for key, ok in tests.items() if not ok])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
