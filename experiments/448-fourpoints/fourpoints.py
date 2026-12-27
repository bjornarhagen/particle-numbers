"""Test three directions chosen by measured lengths and the steady two-call limit."""

import csv
from fractions import Fraction as F
from math import floor, isqrt, lcm
from pathlib import Path


BASE = Path(__file__).resolve().parent
GRIDS = (10, 11, 20, 32, 33, 34, 40)
LOW = F(157, 50)
HIGH = F(22, 7)


def cutoff(m, P):
    x, y = LOW/(2*P), HIGH/(2*P)
    assert 0 < x < y <= 1
    nu = F(3, 64*m)
    assert nu < x-x**3/6 or nu > y
    return int(nu < x-x**3/6)


def split(J, d, k, gap, label):
    """Use turns in units of 1/(4J) to test both answers."""
    N = J//4
    assert 1 <= k <= N-1-label and 0 <= gap <= 4
    n = 1
    if label:
        n = 2 if k % 2 == 0 or k == N-2 else 3
        assert n+k == N or ((n+k) % 2 == 0 and n+k >= 4)
    assert n+k <= N
    e = (k*d+J//2) % J-J//2
    assert abs(e) == gap
    second = 4*n*d+2*e
    for count, phase, sign in ((n, e-4*n, 1), (n+k, -e-4*(n+k), -1)):
        first_error = -4*count-phase
        last_error = (second-4*count*(d+1)-phase+2*J) % (4*J)-2*J
        assert first_error == -sign*e and last_error == sign*e
        assert max(abs(first_error), abs(last_error))*N <= J


def costs(m):
    N = m*m
    J = 4*N
    label, count = [], []
    for d in range(1, J//2+1):
        best, shift = J, None
        for k in range(1, N-1):
            distance = abs((k*d+J//2) % J-J//2)
            if distance < best:
                best, shift = distance, k
        label.append(best)
        split(J, d, shift, best, True)
        extra = abs(((N-1)*d+J//2) % J-J//2)
        if extra < best:
            best, shift = extra, N-1
        count.append(best)
        split(J, d, shift, best, False)
    assert count[3] == label[3] == 4
    ctop, ltop = max(count), max(label)
    bonus = [d for d in range(1, J//2+1)
             if label[d-1] == ltop and count[d-1] < ctop]
    row = (m, J, ctop, ltop, count.count(ctop), label.count(ltop), len(bonus),
           *(bonus+[0, 0])[:2], cutoff(m, N), cutoff(m, N-1))
    return row, bonus


def integral(*coefficients):
    """Integrate an even polynomial from -1 to 1."""
    return sum(F(2*a, 2*i+1) for i, a in enumerate(coefficients))


def model(m, b):
    J = 4*m*m
    eps = F(1, J**5)
    chi = (F(1), F(1, 2), F(1, 2), F(1, 2), F(1, J))[b]
    cap = F(63*J, 128) if b == 3 else F(J, 8)
    A = 1-2*cap/J
    nu = A*chi/(16*m)
    assert A > 0 and nu > 0 and 64*J*nu**2 == (A*chi)**2

    if b == 0:
        heights = [1]*J
        cost, C2 = 0, (1+eps)**2
    else:
        if b == 1:
            parts = [(1, F(1, 13), F(1, 2))]
        elif b == 2:
            parts = [(1, 1-F(1, J), F(5, J))]
        elif b == 3:
            parts = [(1, 0, F(9, 8*J))]
        else:
            parts = [(1, F(1, 2), F(1, 4)), (2, 0, F(3, J))]
            assert parts[0][2]+parts[1][2] < F(1, 2)
        heights = [0]*J
        area = square = cost = 0
        for weight, center, R in parts:
            a = R*integral(1, -2, 1)
            s = R*integral(1, -4, 6, -4, 1)
            h = integral(0, 16, -32, 16)/R
            assert a == 16*R/15 and s == 256*R/315 and h == 256/(105*R)
            area += weight*a
            square += weight**2*s
            cost += weight**2*h
            for j in range(J):
                dx = abs(F(j, J)-center)
                x = min(dx, 1-dx)
                if x < R:
                    assert heights[j] == 0
                    heights[j] = weight*(1-(x/R)**2)**2
        C2 = square+2*eps*area+eps**2
    assert cost <= (LOW*cap)**2*C2 and 9*m*m*C2 >= 1
    assert max(heights) <= 2 and (eps+4*HIGH*nu/(32*m))**2 < nu**2*C2

    # Store measured lengths as integers over a common square root.
    unit = 1 if b == 0 else lcm(*(h.denominator for h in heights))
    w = [int(unit*h) for h in heights]
    assert all(v == unit*h for v, h in zip(w, heights))
    return w, C2*unit**2, A, chi, nu


def sparse(a):
    J = len(a)
    level = list(range(J))
    c = 1
    while c*64 <= J:
        assert len(level) == (J+c-1)//c
        for k, i in enumerate(level):
            for offset in range(1, 34):
                j = level[(k+offset) % len(level)]
                if a[i] > a[j] or (a[i] == a[j] and i < j):
                    yield i, j
                else:
                    yield j, i
        level = [max(level[t:t+2], key=a.__getitem__) for t in range(0, len(level), 2)]
        c *= 2


def choose(w, C2, A, chi, nu):
    J = len(w)
    p = [max(((i+h) % J for h in (-2, -1, 1, 2)), key=lambda v: (w[v], -v))
         for i in range(J)]
    a = [min(w[i], w[p[i]]) for i in range(J)]
    assert 2*sum(z*z for z in a) >= J*C2*(A-nu)**2
    best = a.index(max(a))
    D2 = C2*(nu*J/chi)**2
    if a[best]**2 > D2:
        return (best, -1, best, p[best], -1, 0, 0), [(best, p[best], a[best])]

    # Test both parts of (4) on squared lengths in integer units.
    limit = D2.numerator
    units = [z*z*D2.denominator for z in a]
    def test(i, j):
        q = abs(i-j)
        q = min(q, J-q)
        if q*q*units[j] > limit and 4*q*q*limit <= J*J*units[i]:
            return q
        return 0

    partners = sum(bool(test(best, j)) for j in range(J) if j != best)
    for visits, (i, j) in enumerate(sparse(a), 1):
        q = test(i, j)
        if q:
            assert a[i] >= a[j] and 2 <= q <= J//2 and visits < 67*J
            assert (2*q*nu/chi)**2*C2 <= a[i]**2
            return (best, partners, i, p[i], j, q, visits), [
                (i, p[i], a[i]), (i, j, a[j])]
    raise AssertionError("Missing sparse pair")


def rounded(x, square):
    """Exact floor of x plus the nonnegative square root of square."""
    a, b = x.numerator, x.denominator
    r = isqrt(floor(square*b*b))
    assert r*r <= square*b*b < (r+1)**2
    return (a+r)//b


def updates(y, J, comparisons, C2, delta, nu):
    low, high = 1, J//4
    for index, (i, j, w) in enumerate(comparisons):
        q = (j-i) % J
        if 2*q > J or (2*q == J and j < i):
            i, j, q = j, i, J-q
        t = F(q, J)
        noise2 = C2*(nu/(2*w))**2
        assert w*w > C2*nu**2 and 0 < t <= F(1, 2)
        assert 2*(high-low)*t <= 1 and 2*delta*t < F(1, 2)
        assert 4*noise2 < (F(1, 2)-2*delta*t)**2
        if index+1 == len(comparisons):
            assert 4*noise2 < ((1-2*delta)*t)**2

        # The enlarged count interval is shorter than one turn.
        change = y[j]-y[i]
        center = (low+high)*t/2
        z = change+floor(center-change+F(1, 2))
        assert 2*abs(z-center) < 1
        miss = max(low*t-z, z-high*t)-delta*t
        assert miss <= 0 or miss**2 <= noise2
        low = max(low, -rounded(delta-z/t, noise2/t**2))
        high = min(high, rounded(delta+z/t, noise2/t**2))
        assert low <= high
        yield i, j, t, z, low, high


def trials(m, counts, w, C2, chi, nu, comparisons):
    J = len(w)
    delta = (1-chi)/2
    sites = {j for pair in comparisons for j in pair[:2]}
    assert 2 <= len(sites) <= 3
    phase = {}
    for j in sites:
        assert w[j] > 0 and (4*w[j]*nu/(32*m))**2 <= nu**2*C2
        u = F(j % (J//2), J)
        bend = (1 if j < J//2 else -1)*u*(1-2*u)
        phase[j] = F(1, 7)+delta*bend+(-1)**j*nu/(32*m)
    for i, j, bound in comparisons:
        assert min(w[i], w[j]) >= bound
    total = worst = witness = 0
    for n in counts:
        observed = {j: (F(n*j, J)+phase[j]) % 1 for j in sites}
        for index, (i, j, t, z, lo, hi) in enumerate(
                updates(observed, J, comparisons, C2, delta, nu)):
            assert lo <= n <= hi and z == n*t+phase[j]-phase[i]
            if index == 0:
                assert t <= F(2, J)
                if len(comparisons) == 2:
                    assert ((hi-lo)*comparisons[0][2])**2 <= (nu*J/chi)**2*C2
                size = hi-lo+1
                total += size
                if size > worst:
                    worst, witness = size, n
        assert hi == lo == n
    return len(sites), total, worst, witness


def generate():
    table, arcs, predictions = [], [], {}
    inputs = 0
    for m in GRIDS:
        row, bonus = costs(m)
        table.append(row)
        N = m*m
        predictions["gaps", m] = row[2:4] == (4, 4)
        predictions["extra", m] = bonus == ([] if m % 2 else [N+1, 2*N-2])
        if m == 10:
            predictions["count", m] = row[4] == 20
            predictions["label", m] = row[5] == 22
        predictions["grid", m] = row[9] == (m <= 33)
        predictions["any", m] = row[10] == (m <= 33)
    for idx, m in enumerate(GRIDS+(177,)):
        N, J = m*m, 4*m*m
        counts = (1, 2, 3, N//2, N) if m == 177 else range(1, N+1)
        for b in range(1 if m == 177 else 5):
            w, C2, A, chi, nu = model(m, b)
            data, pairs = choose(w, C2, A, chi, nu)
            best, partners, i, p, j, q, visits = data
            stats = trials(m, counts, w, C2, chi, nu, pairs)
            calls, _, worst, _ = stats
            arcs.append((m, J, b, J-w.count(0), *data, *stats))
            inputs += len(counts)
            if b < 4:
                predictions["calls", m, b] = calls == (2 if b >= 2 else 3)
                if b == 0:
                    predictions["worst", m] = worst == (1, 3, 3, 6, 7, 7, 7, 33)[idx]
                    if m == 177:
                        predictions["q", m] = q == 34
                        predictions["visits", m] = visits > 33*J
            else:
                predictions["best", m] = best == 0
                if m < 20:
                    predictions["partners", m] = partners == -1
                elif m < 40:
                    predictions["partners", m] = partners > 0
                else:
                    predictions["partners", m] = partners == 0
                    predictions["calls", m, b] = calls == 3
                    predictions["broad", m] = all(J < 4*x < 3*J for x in (i, p, j))
    assert len(table) == 7 and len(arcs) == 36 and inputs == 27455
    print("448 input trials", inputs)
    return table, arcs, [key for key, ok in predictions.items() if not ok]


def save(name, columns, rows):
    with (BASE/name).open("w", newline="", encoding="ascii") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)
    print("448", name, len(rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    limits, arcs, misses = generate()
    save("costs.csv", "M J count_gap label_gap count_best label_best extra d1 d2 grid any",
         limits)
    save("arcs.csv", "M J b positive best partners i p j q visits calls first worst n", arcs)
    print("Forecast misses", misses)
