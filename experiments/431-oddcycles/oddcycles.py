"""Shared site errors on odd cycles of relative measurements."""

import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parent
ZERO, HALF = F(0), F(1, 2)


def edge_test(q, k, a, E, d, columns):
    J = q*k
    V = 2*J
    scale = lcm(q, a.denominator, (E/2).denominator)
    step, err = int(a*scale), int(E/2*scale)
    inf = 10*V*scale
    costs = [[inf]*V for _ in range(V)]
    for j in range(V):
        costs[j][j] = 0
    for j in range(J):
        r, l = divmod(j, k)
        change = scale*int(r in columns[l])-d*(scale//q)
        costs[j][(j+1) % J] = costs[(j+1) % J][j] = step
        costs[j][j+J] = costs[j+J][j] = err
        x, y = j+J, (j+k) % J+J
        costs[x][y] = change
        costs[y][x] = -change
    for z in range(V):
        for i, row in enumerate(costs):
            b = row[z]
            if b == inf:
                continue
            for j, c in enumerate(costs[z]):
                if c != inf and b+c < row[j]:
                    row[j] = b+c
            if row[i] < 0:
                return 0, 0
    # A cost is forced when a return path uses exactly its negative.
    if E:
        assert any(costs[j][j+J] == -err or costs[j+J][j] == -err for j in range(J))
    forced = []
    if a:
        for j in range(J):
            nxt = (j+1) % J
            forced.append(int(costs[nxt][j] == -step)-int(costs[j][nxt] == -step))
    return 1, int(not any(v*forced[j-1] == -1 for j, v in enumerate(forced)))


def graphs(q, k, i, a, E):
    if not ((k == 1 and q <= 9) or (q == 3 and k <= 4 and i <= 4)):
        return 0, 0, 0
    total = possible = smooth = 0
    assert k*a+E <= 1
    for d in range(1, q):
        for columns in product(combinations(range(q), d), repeat=k):
            ok, joins = edge_test(q, k, a, E, d, columns)
            total += 1
            possible += ok
            smooth += joins
    assert total == sum(comb(q, d)**k for d in range(1, q)) and possible
    return total, possible, smooth


def report(q, k, n, f, errors):
    J = q*k
    return [(F(n, q)+f[(j+k) % J]-f[j]+errors[(j+k) % J]-errors[j]) % 1
            for j in range(J)]


def check_pair(q, k, i, a, E, closed, d, h, Y):
    J = q*k
    assert len(Y) == len(h) == J and 0 < d < q
    m = [F(d, q)+Y[(j+k) % J]-Y[j] for j in range(J)]
    assert all(x.denominator == 1 for x in m)
    assert all(sum(m[l::k]) == d for l in range(k))
    assert max(abs(x-v) for x, v in zip(Y, h)) == E/2
    for attempt in (0, 1):
        u = [h[(j+1) % J]-v for j, v in enumerate(h)]
        assert sum(u) == 0 and max(map(abs, u)) <= a
        count = sum(abs(v) == a > 0 and v == -u[j-1] for j, v in enumerate(u))
        if attempt == 0:
            opposed = count
            assert bool(opposed) == closed
            if opposed:
                c = (max(h)+min(h))/2
                h = [(63*x+c)/64 for x in h]
        else:
            assert not count
    f = [v/2 for v in h]
    errors = [(x-v)/2 for x, v in zip(Y, h)]
    eta = max(map(abs, errors))
    assert eta > E/4 if closed else eta == E/4
    delta = J*a/2
    n = (delta//q+1)*q
    assert n > delta and n % q == 0 and (n+d) % q == d
    assert report(q, k, n+d, f, errors) == report(q, k, n, [-x for x in f],
                                                 [-y for y in errors])
    counts = graphs(q, k, i, a, E)
    if counts[0]:
        assert closed == (counts[2] == 0)
    return opposed, eta, *counts


def bounds(q, a, d):
    data = [(L, F((L*d) % q, q)) for L in range(1, q) if L*d % q]
    P, minus_L = max((1-r-L*a, -L) for L, r in data)
    N, minus_M = max((r-L*a, -L) for L, r in data)
    return max(ZERO, P, N), P, -minus_L, N, -minus_M


def one_cycle(q, i):
    a = F(i, 2*q)
    options = {d: bounds(q, a, d) for d in range(1, q)}
    E = min(v[0] for v in options.values())
    tied = [d for d, v in options.items() if v[0] == E]
    smooth = [d for d in tied if a == 0 or options[d][1] < E or options[d][3] < E]
    d = min(smooth or tied)
    _, P, L, N, M = options[d]
    if q == 3:
        assert E == max(0, F(2, 3)-a) and smooth
    if (q, i) == (5, 2):
        assert E == P == N == F(2, 5) and not smooth and (d, L, M) == (2, 1, 2)
        assert options[1][0] == options[4][0] == F(3, 5)
    plus = minus = a
    if a and P < E:
        plus -= min(a/2, (E-P)/(2*q))
    elif a and N < E:
        minus -= min(a/2, (E-N)/(2*q))
    Y = [F(-j*d, q) % 1 for j in range(q)]
    h = [min(Y[r]+E/2+min(plus*((j-r) % q), minus*((r-j) % q)) for r in range(q))
         for j in range(q)]
    assert all(-minus <= h[j]-h[j-1] <= plus for j in range(q))
    closed = not smooth
    extra = check_pair(q, 1, i, a, E, closed, d, h, Y)
    return (q, i, a, q*a/2, E/4, int(closed), int(E > 0 or closed),
            len(tied), d, P, L, N, M, *extra)


def table(q, k, a, E):
    if q > 3 and a == 0:
        d = min(range(1, q), key=lambda r: bounds(q, a, r)[0])
        Y = [F(-r*d, q) % 1 for r in range(q) for _ in range(k)]
        return d, [E/2]*(q*k), Y
    s = min(a, HALF)
    scale = F(1)
    if q == 3 and a < F(1, 3*k):
        s = F(1, 3*k)
        scale = a/s
    h = [ZERO]
    for r in range(q):
        x = (HALF if r < 2 else s)-F(1, q)
        for _ in range(k-1):
            h.append(h[-1]+scale*x/(k-1))
        h.append(h[-1]+scale*(s if not r else -s))
    assert h.pop() == 0
    w = [-E/2]*k+[E/2]*k
    for j in range(q*k):
        D = F(1, q)+h[(j+k) % (q*k)]-h[j]
        if j < k:
            assert D == 1-E
        elif j+k < q*k:
            assert D >= 0
            w.append(w[j]-D)
        else:
            assert D >= 0 and w[j]-D == -E/2
    return 1, h, [x+b for x, b in zip(h, w)]


def many():
    for q in (3, 5, 7, 9, 15):
        for k in (2, 3, 4, 8, 32):
            T = (HALF-F(1, q))/(k-1)
            if q == 3:
                cases = [F(x, 2*q*k) for x in (0, 1, 2, 3, 4, 3*k, 3*k+1)]
            else:
                cases = [ZERO, (T+HALF)/2, HALF, HALF+F(1, q)]
            for i, a in enumerate(cases):
                if q == 3:
                    E = max(ZERO, HALF-a, F(2, 3)-(1+F(k, 2))*a)
                elif a == 0:
                    E = min(bounds(q, a, r)[0] for r in range(1, q))
                else:
                    assert a > T
                    E = max(ZERO, HALF-a)
                d, h, Y = table(q, k, a, E)
                closed = q == 3 and k == 2 and 0 < a <= F(1, 6)
                extra = check_pair(q, k, i, a, E, closed, d, h, Y)
                direct = min(F(1, q), max(ZERO, HALF-a))/2
                yield (q, k, i, a, a*q*k/2, E/4, int(closed), int(E > 0 or closed),
                       d, direct, *extra)


def example():
    for n, sign in ((4, 1), (3, -1)):
        f = [F(sign*x, 360) for x in (0, 60, 30)]
        w = [F(sign*x, 360) for x in (-30, 30, 0)]
        assert max(abs(f[j]-f[j-1]) for j in range(3)) == F(1, 6)
        assert max(map(abs, w)) == F(1, 12)
        assert [360*v for v in report(3, 1, n, f, w)] == [240, 60, 60]


def save(name, columns, rows):
    with (ROOT/name).open("w", encoding="ascii", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)
    print("431", name, len(rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    example()
    odd = range(3, 26, 2)
    single = [one_cycle(q, i) for q in odd for i in range(2*q+1)]
    multi = list(many())
    assert len(single) == 348 and len(multi) == 115
    ends = {q: [r[1] for r in single if r[0] == q and r[5]] for q in odd}
    tests = {"cycles": sum(r[6] for r in single) == 180,
             "collisions": sum(r[7] for r in multi) == 65,
             "triangle": not ends[3],
             "four": {1, 2, 4, 10} <= set(ends[13]),
             "closed": sum(r[6] for r in multi) == 2,
             "larger": sum(r[5] > r[9] for r in multi) == 25,
             "equal": sum(r[5] == r[9] for r in multi) == 56,
             "tie": any(r[:3] == (9, 8, 1) and r[5] == r[9] > 0 for r in multi),
             "graphs": sum(r[-3] for r in single+multi) == 13122}
    for q in odd[1:]:
        tests["last", q] = max(ends[q], default=-1) == q-3
    save("cycles.csv", "q i a delta limit closed exact winners d P L N M "
         "opposed bad_eta graphs feasible smooth", single)
    save("collisions.csv", "q k i a delta limit closed exact d direct "
         "opposed bad_eta graphs feasible smooth", multi)
    print("Forecast misses", [key for key, ok in tests.items() if not ok])
