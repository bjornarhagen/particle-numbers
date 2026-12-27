"""348. Independent reciprocal angles, clipped adverse movements and cosine bounds."""
import argparse
import csv
from fractions import Fraction as Q
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
S = 10**72


class Score:
    def __init__(self):
        self.hits = 0
        self.missed = []
        self.open = []

    def test(self, case, label, resolved, correct):
        if not resolved:
            self.open.append((case, label))
        elif correct:
            self.hits += 1
        else:
            self.missed.append((case, label))


def read(filename, columns, count):
    with (BASE/filename).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == columns.split()
        rows = list(reader)
    assert len(rows) == count and all(len(row) == len(columns.split()) for row in rows)
    return iter(rows)


def upward(x, y):
    return -(-x//y)


def sqrt_grid(x):
    k = isqrt(x*S*S)
    return k, k+int(k*k != x*S*S)


def circle_constant():
    # π/4 = atan(1/2)+atan(1/3). Keep both alternating bounds.
    lo = hi = Q(0)
    for d in (2, 3):
        t = Q(1, d)
        partial = Q(0)
        for j in range(128):
            partial += t/(2*j+1)
            t /= -d*d
        lo += partial
        hi += partial+t/257
    return floor(4*S*lo), ceil(4*S*hi)


PI = circle_constant()


def deficit(angle):
    """1−cos(2π angle) by nested products through the 39th and 40th terms."""
    l = (2*PI[0]*angle[0]//S)**2
    r = upward(2*PI[1]*angle[1], S)**2
    low, high = 0, upward(r, S*79*80)
    for j in range(39, 0, -1):
        den = S*S*2*j*(2*j-1)
        assert 0 <= low <= high <= S
        low, high = (S-high)*l//den, upward((S-low)*r, den)
    return low, high


def parameters(h):
    d = h*h+4
    roots = sqrt_grid(d)
    alpha = 2*S*S//(roots[1]+h*S), upward(2*S*S, roots[0]+h*S)
    gap = {1: 4, 2: 2, 3: 3, 4: 4, 8: 4}[h]
    # Setting (n, p/q, 1/k), using 2R n²/(sqrt(R²+n²)+R).
    settings = [(1, h, 2, h)]
    if h == 1:
        settings.append((2, 1, 1, 4))
    if h == 2:
        settings.append((1, 1, 1, 2))
    for n, p, q, k in settings:
        x, y = sqrt_grid(p*p+q*q*n*n)
        num = 2*p*n*n*S*S
        lo, hi = num//(k*(y+p*S)), upward(num, k*(x+p*S))
        assert lo <= alpha[1] and hi >= alpha[0] and hi-lo <= 3
    return d, roots, alpha, gap


def threshold(n, target, u, v, roots, weight, a, velocity):
    # Budget p/den. Work on the common grid S*den before comparing distances.
    den = 1 << (64+2*n.bit_length())
    cap = S*den//2
    ul, uh = u[0]*den, u[1]*den
    vl, vh = v[0]*den, v[1]*den
    rl, rh = roots
    bl, bh = velocity
    factor = weight*S
    step = a*S

    def sign(p):
        if target:
            best = factor*max(0, vh-bl*p)-rl*min(cap, ul+step*p)
            worst = factor*max(0, vl-bh*p)-rh*min(cap, uh+step*p)
        else:
            best = rh*max(0, uh-step*p)-factor*min(cap, vl+bl*p)
            worst = rl*max(0, ul-step*p)-factor*min(cap, vh+bh*p)
        return 1 if worst > 0 else (-1 if best < 0 else 0)

    low, high = 0, den
    assert sign(low) == 1 and sign(high) == -1
    while high-low > 1:
        middle = (low+high)//2
        result = sign(middle)
        if result == 1:
            low = middle
        elif result == -1:
            high = middle
        else:
            # A boundary on a grid point is covered by its two neighbors.
            low, high = middle-1, middle+1
            break
    if not (low > 0 and sign(low) == 1 and sign(high) == -1):
        raise ArithmeticError(f"Unresolved clipped threshold at {n}")
    return Q(low, den), Q(high, den)


def classify(h, n, settings):
    d, roots, alpha, gap = settings
    previous, current = 0, 1
    while current < n:
        previous, current = current, h*current+previous
    member = current == n
    a, b = n*alpha[0], n*alpha[1]
    m = (2*b+S)//(2*S)
    assert max(abs(a-m*S), abs(b-m*S)) < S//2
    assert a > m*S or b < m*S
    u = sorted((abs(m*S-a), abs(m*S-b)))
    x, y = sqrt_grid(n*n+1)
    v = S*S//(n*S+y), upward(S*S, n*S+x)
    assert 0 < u[0] <= u[1] < S//2 and 0 < v[0] <= v[1] < S//2
    # (2m+hn)²−D n² is four times the signed quadratic expression.
    k, rem = divmod(abs((2*m+h*n)**2-d*n*n), 4)
    assert rem == 0 and (k == 1 if member else k >= gap)
    if h == 1:
        assert (u[1] < 2*v[0] if member else u[0] > 2*v[1])
        if n == 2:
            assert m == 1 and u[0] <= v[1] and u[1] >= v[0]
        else:
            assert (u[1] < v[0] if member else u[0] > v[1])
        if n == 1:
            assert 2*v[0] > S//2 and S-2*v[0] < u[0]
        else:
            assert 2*v[1] < S//2
    e = threshold(n, member, u, v, roots, gap+1, 1, (S, S))
    speed = 2*n*n*S*S//(S+y), upward(2*n*n*S*S, S+x)
    p = threshold(n, member, u, v, roots, gap+1, n, speed)
    a, b = deficit(u)
    c, f = deficit(v)
    low, high = 2*(100*c-9*d*b), 2*(100*f-9*d*a)
    if not member:
        low, high = -high, -low
    assert 0 < low <= high

    def normalize(x):
        return Q(x[0], S), Q(x[1], S)

    return (m, k, int(member), normalize(u), normalize(v), e, p, normalize((low, high)))


def scaled(values, n):
    return [(lo*t, hi*t) for (lo, hi), t in zip(values, (n, n*n, n*n))]


def billionths(interval):
    left, right = [floor(x*10**9) for x in interval]
    if left != right:
        raise ArithmeticError("Unresolved billionth rounding")
    return left


def asymptotes(settings, k):
    _, roots, _, gap = settings
    brackets = []
    for times in (1, 2):
        brackets.append(tuple(Q((gap-1)*S, 2*(r+times*(gap+1)*S)) for r in reversed(roots)))
    brackets.append(tuple(Q(4*abs(25-9*k*k)*p*p, S*S) for p in PI))
    return brackets


def limits(h, settings, cases, table, score, details):
    benchmark = asymptotes(settings, 1)[0]
    for end in (16, 64, 256, 1024, 4096):
        counts = range(1, end+1)
        winners = []
        minima = []
        for column in (5, 6, 7):
            n = min(counts, key=lambda i: cases[i][column][0])
            iv = cases[n][column]
            if not all(iv[1] < cases[i][column][0] for i in counts if i != n):
                raise ArithmeticError(f"Open minimum h={h}, M={end}, column={column}")
            winners.append(n)
            minima.append(iv)
        values = scaled(minima, end)
        total = sum(cases[i][2] for i in counts)
        row = [h, end, total, *map(billionths, values), *winners]
        agree = next(table) == list(map(str, row))
        key = h, end
        score.test(key, "limits fields", agree, True)
        for name, n in zip(("reading K", "setting K", "intensity K"), winners):
            score.test(key, name, agree, cases[n][1] in (1, settings[3]))
        success = values[0][1] < 2*benchmark[0]
        failure = values[0][0] >= 2*benchmark[1]
        score.test(key, "reading under twice limit", agree and (success or failure), success)
        if details:
            print("h, M", h, end, "winners", winners, "K", [cases[n][1] for n in winners],
                  "scaled minima", *(f"{float(iv[0]):.8f}" for iv in values))


def families(h, gap):
    for n in range(1, 17):
        yield "small", n, n
    for name in ("target", "next"):
        seq = [1, h] if name == "target" else ([2, 2*h] if gap == 4 else [1, h+1])
        while len(seq) <= 16:
            seq.append(seq[-2]+h*seq[-1])
        for j in (4, 8, 12, 16):
            yield name, j, seq[j]


def examples(h, settings, cases, table, score, details):
    for name, j, n in families(h, settings[3]):
        if n not in cases:
            cases[n] = classify(h, n, settings)
        m, k, member, u, v, e, p, light = cases[n]
        if name != "small":
            assert k == (1 if name == "target" else settings[3])
        values = scaled((e, p, light), n)
        key = h, name, j
        row = [*key, n, m, k, member, *map(billionths, [u, v, *values])]
        agree = next(table) == list(map(str, row))
        score.test(key, "example fields", agree, True)
        if name != "small" and j >= 8:
            bounds = asymptotes(settings, k)
            for label, (lo, hi), (a, b) in zip(("reading", "setting", "intensity"), values, bounds):
                passed = 100*lo >= 99*b and 100*hi <= 101*a
                failed = 100*hi < 99*a or 100*lo > 101*b
                score.test(key, label+" within 1 percent", agree and (passed or failed), passed)
            if details:
                print("h, family, j", *key, "n", n, "ratios to limits",
                      *(f"{float(x[0]/y[0]):.9f}" for x, y in zip(values, bounds)))


def check(details):
    score = Score()
    prefixes = read("limits.csv", "h M targets M_E M2_P M2_J n_E n_P n_J", 25)
    samples = read("examples.csv", "h family index n m K match u v n_E n2_P n2_J", 120)
    for h in (1, 2, 3, 4, 8):
        settings = parameters(h)
        cases = {n: classify(h, n, settings) for n in range(1, 4097)}
        limits(h, settings, cases, prefixes, score, details)
        examples(h, settings, cases, samples, score, details)
    assert next(prefixes, None) is None and next(samples, None) is None
    assert score.hits+len(score.missed)+len(score.open) == 335
    print("348 checked 25 prefix margins and 120 examples with independent angular tests.")
    print("Hits", score.hits)
    print("Misses", len(score.missed), score.missed)
    print("Unresolved", len(score.open), score.open)
    if score.open:
        raise SystemExit("Resolve the open comparisons before interpreting them")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
