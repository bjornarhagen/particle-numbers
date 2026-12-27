"""Angular resolution, common reports and recovery of a remainder."""

import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
SIZES = 3, 4, 5, 6, 7, 8, 9, 10, 16, 19
HALF = F(1, 2)


def centered(t):
    return (t+HALF) % 1-HALF


def smooth(u, a):
    assert sum(u) == 0 and max(map(abs, u)) <= a
    if not a:
        assert not any(u)
        return
    joins = [F(0)]*len(u)
    for j, step in enumerate(u):
        if abs(step) == a:
            for at in (j, (j+1) % len(u)):
                assert joins[at] in (0, step)
                joins[at] = step
    for j, step in enumerate(u):
        v, w = joins[j], joins[(j+1) % len(u)]
        if abs(step) == a:
            assert v == w == step
        else:
            b = (a-abs(step))/(4*a)
            c = (step-b*(v+w)/2)/(1-b)
            assert 0 < b <= F(1, 4) and max(abs(v), abs(c), abs(w)) <= a
            assert c + b*(v-c)/2 + b*(w-c)/2 == step


def differences(q, k, a, s, mode, limit):
    J = q*k
    u, w = [], [F(0)]*J
    if mode:
        d = q//2
        for r in range(q):
            sign = (-1)**r
            u.extend([F(0)]*(k-1)+[sign*s])
            w[r*k:(r+1)*k] = [-sign*(HALF-s)/2]*k
    elif 2*limit == F(1, q):
        d = 1
        u = [F(0)]*J
    elif k == 1:
        d = q//2
        u = [s]*d+[-s*d/(q-d)]*(q-d)
    else:
        d = 1
        for r in range(q):
            x = (HALF if r < 2 else s)-F(1, q)
            u.extend([x/(k-1)]*(k-1)+[s if r == 0 else -s])
    assert sum(u) == 0 and max(map(abs, u)) <= a
    ring = u+u[:k]
    D = [F(d, q)+sum(ring[j:j+k]) for j in range(J)]
    for j in range(J):
        step = D[(j+1) % J]-D[j]
        assert step == ring[j+k]-u[j] and abs(step) <= 2*a
    assert all(sum(D[l::k]) == d for l in range(k))
    if mode:
        assert all((D[j]+w[(j+k) % J]-w[j]) % 1 == 0 for j in range(J))
        cost = max(map(abs, w))/2
    else:
        cost = max(abs(centered(x)) for x in D)/2
    return d, u, D, w, cost


def collision(q, k, a, mode, limit, closed):
    t = F((q+1)//2, q) if k == 1 else HALF
    d, steps, D, w, cost = differences(q, k, a, min(t, a), mode, limit)
    assert cost == limit
    extreme = sum(abs(u) == a > 0 for u in steps)
    opposed = sum(abs(u) == a > 0 and u == -steps[j-1] for j, u in enumerate(steps))
    assert bool(opposed) == closed
    if opposed:
        new_d, steps, D, w, cost = differences(q, k, a, 63*a/64, mode, limit)
        assert new_d == d and cost == limit+a/(256 if mode else 128)
    smooth(steps, a)
    J = q*k
    delta = a*J/2
    second = (delta//q+1)*q
    first = second+d
    assert first > second > delta and second % q == 0 and first % q == d
    for j, x in enumerate(D):
        shift = (x-F(d, q))/2
        y, z = F(first, q)+shift, F(second, q)-shift
        assert y-z == x
        if mode:
            e, f = w[j]/2, w[(j+k) % J]/2
            assert max(abs(e), abs(f)) <= cost
            assert (y+f-e) % 1 == (z-f+e) % 1
        else:
            error = centered(x)/2
            assert abs(error) <= cost and (y-error) % 1 == (z+error) % 1
    return d, extreme, opposed, cost


def impossible(q, k, a, mode, limit, d, columns):
    J = q*k
    V = (1+mode)*J
    unit = lcm(a.denominator, limit.denominator, q)
    graph = [[None]*V for _ in range(V)]
    for x in range(V):
        graph[x][x] = (0, 0)

    def edge(x, y, cost, strict):
        bound = cost*unit
        assert bound == int(bound)
        pair = int(bound), -int(strict)
        if graph[x][y] is None or pair < graph[x][y]:
            graph[x][y] = pair

    for j in range(J):
        r, l = divmod(j, k)
        offset = int(r in columns[l])-F(d, q)
        edge(j, (j+1) % J, a, False)
        edge((j+1) % J, j, a, False)
        h = (j+k) % J
        if mode:
            edge(j, j+J, 2*limit, True)
            edge(j+J, j, 2*limit, True)
            edge(j+J, h+J, offset, False)
            edge(h+J, j+J, -offset, False)
        else:
            edge(j, h, 2*limit+offset, True)
            edge(h, j, 2*limit-offset, True)
    for p in range(V):
        for x in range(V):
            left = graph[x][p]
            if left is None:
                continue
            for y, right in enumerate(graph[p]):
                if right is not None:
                    path = (left[0]+right[0], left[1]+right[1])
                    if graph[x][y] is None or path < graph[x][y]:
                        graph[x][y] = path
        if any(graph[x][x] < (0, 0) for x in range(V)):
            return True
    return False


def graphs(q, k, a, mode, limit):
    if not limit or q > 5 or k > 2:
        return 0
    total = 0
    for d in range(1, q):
        for columns in product(combinations(range(q), d), repeat=k):
            assert impossible(q, k, a, mode, limit, d, columns)
            total += 1
    assert total == sum(comb(q, d)**k for d in range(1, q))
    return total


def rounded(x):
    assert x % 1 != HALF
    return (x+HALF)//1


def running(z):
    values = [z[0]]
    for j in range(1, len(z)):
        step = centered(z[j]-z[j-1])
        assert abs(step) < HALF
        values.append(values[-1]+step)
    assert abs(values[0]-values[-1]) < HALF
    return values


def candidate(q, a, eta, z):
    good = []
    for r in range(q):
        shifts = [centered(value-F(r, q)) for value in z]
        if max(map(abs, shifts)) <= a/2+eta and abs(sum(shifts)) <= q*eta:
            good.append(r)
    assert len(good) == 1
    return good[0]


def example():
    f = [F(x, 360) for x in (0, -30, -60, -60, -50, -30)]
    smooth([f[(j+1) % 6]-f[j] for j in range(6)], F(1, 6))
    z = [(1+f[(j+2) % 6]-f[j]) % 1 for j in range(6)]
    assert [360*x for x in z] == [300, 330, 10, 30, 50, 0]
    assert sum(running(z)[::2]) == 3


def recover(q, k, mode, a, delta, eta):
    J = q*k
    f = [15*a*min(j, J-j)/32 for j in range(J)]
    smooth([f[(j+1) % J]-f[j] for j in range(J)], a/2)
    tests = correct = naive = wraps = 0
    for r in range(q):
        n = (delta//q+1)*q+r
        assert n % q == r and n > delta
        y = [F(n, q)+f[(j+k) % J]-f[j] for j in range(J)]
        for span in (J, 1, k):
            e = [eta*(-1)**(j//span) for j in range(J)]
            z = []
            for j in range(J):
                b = e[(j+k) % J]-e[j] if mode else e[j]
                report = (y[j]+b) % 1
                assert abs(centered(report-y[j])) <= (1+mode)*eta
                z.append(report)
            if k == 1 and q % 2 and not mode:
                answer = candidate(q, a, eta, z)
            else:
                total = sum(running(z)[::k])
                assert abs(centered(total)) <= (0 if mode else q*eta)
                answer = rounded(total) % q
            tests += 1
            correct += answer == r
            naive += rounded(sum(z[::k])) % q == r
            wraps += any(abs(v-z[j-1]) > HALF for j, v in enumerate(z))
    assert correct == tests == 3*q
    return eta, tests, correct, naive, wraps


def resolution(q, k, mode, t, a):
    if mode:
        return max(F(0), HALF-a)/4, k == 1 and 0 < a <= HALF
    limit = min(F(1, q), max(F(0), t-a))/2
    closed = k == 1 and q % 2 == 0 and HALF-F(1, q) < a <= HALF
    return limit, closed


def tables():
    bounds, readings = [], []
    direct = {}
    wins = 0
    for q in SIZES:
        for k in (1, 2, 3, 8):
            t = F((q+1)//2, q) if k == 1 else HALF
            p = t-F(1, q)
            cases = F(0), p/2, p, t-F(1, 2*q), t, t+F(1, q)
            for mode in range(1 if q % 2 else 2):
                for i, a in enumerate(cases):
                    delta = a*q*k/2
                    limit, closed = resolution(q, k, mode, t, a)
                    exact = limit > 0 or closed
                    if mode == 0:
                        direct[q, k, i] = limit
                    else:
                        wins += limit > direct[q, k, i]
                    witness = collision(q, k, a, mode, limit, closed)
                    count = graphs(q, k, a, mode, limit)
                    bounds.append((q, k, mode, i, a, delta, limit, int(closed),
                                   int(exact), *witness, count))
                    if exact:
                        eta = limit if closed else 63*limit/64
                        readings.append((q, k, mode, i, *recover(q, k, mode, a, delta, eta)))
    assert len(bounds) == 360 and len(bounds)-len(direct) == 120
    tests = {"decoders": len(readings) == 250, "shared": wins == 28,
             "graphs": sum(row[-1] for row in bounds) == 1872}
    for mode in (0, 1):
        tests["closed", mode] = sum(r[7] for r in bounds if r[2] == mode) == (10, 20)[mode]
    for r in readings:
        tests["naive", *r[:4]] = r[-2] < r[5]
        tests["wrap", *r[:4]] = r[-1] > 0
    return bounds, readings, [key for key, ok in tests.items() if not ok]


def write(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as target:
        data = csv.writer(target, lineterminator="\n")
        data.writerow(header.split())
        data.writerows(rows)
    print("426", name, len(rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    example()
    thresholds, decoders, misses = tables()
    write("thresholds.csv", "q k mode i a delta limit closed exact "
          "d extreme opposed bad_eta graphs", thresholds)
    write("decoders.csv", "q k mode i eta tested correct naive wraps", decoders)
    print("Forecast misses", misses)
