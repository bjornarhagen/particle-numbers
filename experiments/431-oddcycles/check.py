"""Independent verification of shared-angle ambiguity on odd cycles."""

import argparse
import csv
from fractions import Fraction as Q
from math import floor
from pathlib import Path


HERE = Path(__file__).resolve().parent


def table(name, header):
    with (HERE/name).open(encoding="ascii", newline="") as source:
        rows = list(csv.reader(source))
    assert rows[0] == header.split()
    return iter(rows[1:])


def test_mask(q, k, a, E, d, m):
    # Even vertices stand for h, odd ones for Y.
    J = q*k
    V = J*2
    factor = q*a.denominator*2*E.denominator
    cap, gap = int(factor*a), int(factor*E/2)
    edges = []
    for j in range(J):
        i = 2*j
        nxt = (i+2) % V
        end = (i+2*k+1) % V
        diff = factor*m[j]-factor//q*d
        edges.extend(((i, nxt, cap), (nxt, i, cap),
                      (i, i+1, gap), (i+1, i, gap),
                      (i+1, end, diff), (end, i+1, -diff)))
    values = [0]*V
    for _ in range(V):
        old = values
        values = old.copy()
        for i, j, c in edges:
            x = old[i]+c
            if x < values[j]:
                values[j] = x
    if values != old:
        return False, False

    tight = [set() for _ in range(V)]
    for i, j, c in edges:
        assert values[j]-values[i] <= c
        if values[j]-values[i] == c:
            tight[i].add(j)

    def reach(start):
        queue = [start]
        found = {start}
        while queue:
            node = queue.pop()
            for child in tight[node]-found:
                queue.append(child)
                found.add(child)
        return found

    paths = [reach(j) for j in range(V)]

    def forced(i, j):
        return j in tight[i] and i in paths[j]

    samples = range(0, V, 2)
    if E:
        assert any(forced(i, i+1) or forced(i+1, i) for i in samples)
    for i in samples:
        left, right = (i-2) % V, (i+2) % V
        if a and ((forced(left, i) and forced(right, i)) or
                  (forced(i, left) and forced(i, right))):
            return True, False
    return True, True


def graph_counts(q, k, case, a, E, closed):
    if k == 1:
        active = q < 10
    else:
        active = q == 3 and k in (2, 3, 4) and case < 5
    if not active:
        return 0, 0, 0
    assert a*k+E <= 1
    n = feasible = smooth = 0
    for mask in range(1 << (q*k)):
        bits = [int(x) for x in format(mask, f"0{q*k}b")]
        sums = {sum(bits[j::k]) for j in range(k)}
        if len(sums) != 1:
            continue
        d = sums.pop()
        if 0 < d < q:
            n += 1
            ok, valid = test_mask(q, k, a, E, d, bits)
            feasible += ok
            smooth += valid
    assert 0 < feasible <= n and (smooth == 0) == closed
    return n, feasible, smooth


def shift(v, k=1):
    return [y-x for x, y in zip(v, v[k:]+v[:k])]


def opposed(h, a):
    steps = shift(h)
    assert max(map(abs, steps)) <= a and sum(steps) == 0
    return sum(abs(y) == 2*a for y in shift(steps)) if a else 0


def verify_pair(q, k, case, a, E, closed, d, h, Y):
    nsteps = shift(Y, k)
    code = [Q(d, q)+v for v in nsteps]
    assert all(x == floor(x) for x in code)
    assert {sum(code[c::k]) for c in range(k)} == {d}
    assert 2*max(abs(x-y) for x, y in zip(h, Y)) == E
    n = opposed(h, a)
    assert closed == (n > 0)
    if n:
        center = max(h)-(max(h)-min(h))/2
        h = [x+(center-x)/64 for x in h]
    assert opposed(h, a) == 0
    error = [(y-x)/2 for x, y in zip(h, Y)]
    cost = max(map(abs, error))
    assert 4*cost >= E and (4*cost > E) == closed
    delta = a*q*k/2
    base = (1+floor(delta/q))*q
    assert base > delta and base % q == 0 and (base+d) % q == d != 0
    for step, noise, bit in zip(shift(h, k), shift(error, k), code):
        high = Q(base+d, q)+step/2+noise
        low = Q(base, q)-step/2-noise
        assert high-low == bit and high % 1 == low % 1
    metrics = graph_counts(q, k, case, a, E, closed)
    return n, cost, *metrics


def lift_cost(q, d, i):
    # Work in integer units of 1/(2q) from the running residues.
    Y = [0]
    for _ in range(q-1):
        Y.append((Y[-1]-2*d) % (2*q))
    signs = {}
    for length in range(1, q):
        v = shift(Y, length)
        if not any(v):
            continue
        signs[length] = max(v)-length*i, -min(v)-length*i
    P = max(x[0] for x in signs.values())
    N = max(x[1] for x in signs.values())
    L = min(j for j in signs if signs[j][0] == P)
    M = min(j for j in signs if signs[j][1] == N)
    return (max(0, P, N), i > 0 and P == N >= 0, d,
            Q(P, 2*q), L, Q(N, 2*q), M, [Q(y, 2*q) for y in Y])


def cycles(q, i):
    rows = sorted(lift_cost(q, d, i) for d in range(1, q))
    value, closed, d, P, L, N, M, Y = rows[0]
    winners = sum(r[0] == value for r in rows)
    E, a = Q(value, 2*q), Q(i, 2*q)
    forward, back = a, a
    if P < E:
        forward -= min(a/2, (E-P)/(2*q))
    elif N < E:
        back -= min(a/2, (E-N)/(2*q))
    if q == 5 and i == 2:
        assert winners == 2 and (d, L, M) == (2, 1, 2)
        assert closed and P == E == N == Q(2, 5) and rows[-1][0] == rows[-2][0] == 6
    h = [x+E/2 for x in Y]
    for _ in range(q-1):
        h = [min(h[j], h[j-1]+forward, h[(j+1) % q]+back) for j in range(q)]
    assert min(shift(h)) >= -back and max(shift(h)) <= forward
    pair = verify_pair(q, 1, i, a, E, closed, d, h, Y)
    return (q, i, a, Q(i, 4), E/4, int(closed), int(E > 0 or closed),
            winners, d, P, L, N, M, *pair)


def multiple(q, k, i):
    if q == 3:
        delta = [Q(v, 4) for v in [0, 1, 2, 3, 4, 3*k, 3*k+1]][i]
        a = 2*delta/(3*k)
    else:
        a = [Q(0), Q(q*k-2, 4*q*(k-1)), Q(1, 2), Q(q+2, 2*q)][i]
        delta = q*k*a/2
    closed = q == 3 and k == 2 and i in (1, 2)
    if q > 3 and not a:
        score, _, d, *data = min(lift_cost(q, j, 0) for j in range(1, q))
        E = Q(score, 2*q)
        Y = [x for x in data[-1] for _ in range(k)]
        h = [E/2]*len(Y)
    else:
        d = 1
        P = Q(q-2, 2*q)
        if q == 3 and 2*delta <= 1:
            s = Q(1, 3*k)
            ratio = 2*delta
            E = Q(2, 3)-ratio*(Q(1, 6)+s)
        else:
            ratio = Q(1)
            s = min(Q(1, 2), a)
            E = Q(1, 2)-s
        h = []
        for row in range(q):
            if row == 0:
                start = Q(0)
            elif row == 1:
                start = P+s
            else:
                start = 1-Q(row, q)
            span = P if row <= 1 else s-Q(1, q)
            h.extend(ratio*(start+span*Q(t, k-1)) for t in range(k))
        Y = [v-E/2 for v in h[:k]]
        for j in range(q*k-k):
            Y.append(Y[j]+int(j < k)-Q(1, q))
    direct = max(Q(0), min(Q(1, 2*q), Q(1, 4)-a/2))
    pair = verify_pair(q, k, i, a, E, closed, d, h, Y)
    return (q, k, i, a, delta, E/4, int(closed), int(E > 0 or closed), d, direct, *pair)


def degrees():
    f = [0, 60, 30]
    errors = [-30, 30, 0]
    assert shift(f) == [60, -30, -30] and max(map(abs, errors)) == 30
    assert opposed(f, 60) == 0
    offsets = [x+y for x, y in zip(f, errors)]
    for n, sign in [(3, -1), (4, 1)]:
        phases = [120*n*j+sign*v for j, v in enumerate(offsets)]
        assert [v % 360 for v in shift(phases)] == [240, 60, 60]


def audit(detailed):
    degrees()
    one = table("cycles.csv", "q i a delta limit closed exact winners d P L N M "
                "opposed bad_eta graphs feasible smooth")
    many = table("collisions.csv", "q k i a delta limit closed exact d direct "
                 "opposed bad_eta graphs feasible smooth")
    tests = {}
    count = checked = success = 0
    for q in range(3, 26, 2):
        closed = []
        for i in range(2*q+1):
            row = cycles(q, i)
            assert next(one, None) == list(map(str, row)), row
            if detailed:
                print("431 cycle", *row)
            count += 1
            if row[5]:
                closed.append(i)
            success += row[6]
            checked += row[-3]
        if q == 3:
            tests[q] = not closed
        else:
            tests[q] = bool(closed) and closed[-1] == q-3
        if q == 13:
            tests["four"] = all(x in closed for x in (1, 2, 4, 10))
    assert next(one, None) is None and count == 348
    tests["cycles"] = success == 180
    n = same = higher = ends = exact = 0
    for q in (3, 5, 7, 9, 15):
        for k in (2, 3, 4, 8, 32):
            for i in range(7 if q == 3 else 4):
                row = multiple(q, k, i)
                assert next(many, None) == list(map(str, row)), row
                if detailed:
                    print("431 collision", *row)
                n += 1
                same += row[5] == row[9]
                higher += row[5] > row[9]
                ends += row[6]
                exact += row[7]
                checked += row[-3]
                if (q, k, i) == (9, 8, 1):
                    tests["tie"] = row[9] == row[5] > 0
    assert next(many, None) is None and n == 115
    tests.update(exact=exact == 65, same=same == 56, higher=higher == 25,
                 ends=ends == 2, graphs=checked == 13122)
    print("431 checked", count, "cycles,", n, "collisions and", checked, "graphs")
    print("Forecast misses", [name for name, ok in tests.items() if not ok])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
