"""415. Verify the two-site table and recover the pulse train by symmetry."""
import argparse
import csv
from fractions import Fraction as F
from math import gcd
from pathlib import Path


BASE = Path(__file__).resolve().parent
NUMBERS = range(2, 101)
PRIMES = set(NUMBERS)-{a*b for a in NUMBERS for b in NUMBERS}


def read(name, columns, count):
    with (BASE/name).open(newline="") as stream:
        table = list(csv.reader(stream))
    assert table[0] == columns.split() and len(table) == count+1
    assert all(len(row) == len(table[0]) for row in table)
    return iter(table[1:])


def nearest(t, gaps):
    choices = []
    for d in gaps:
        angle = d*t
        choices.append((abs(angle-round(angle)), d))
    return min(choices)


def cases(test, details):
    rows = read("cases.csv", "N goal delta missing maximum t d success", 582)
    for n in range(4, 101):
        all_counts = set(range(1, n+1))
        for goal in (0, 1):
            if goal:
                gaps = {abs(p-c) for p in all_counts & PRIMES for c in all_counts-PRIMES}
                m = n-2 if n in PRIMES else n-1
            else:
                gaps = set(range(1, n))
                m = n
            test((n, goal), "initial gaps", set(range(1, m)) <= gaps)
            test((n, goal), "multiples", not any(d % m == 0 for d in gaps))
            chosen = []
            for delta in (F(0), F(1, 4), F(1, 2)):
                case = n, goal, delta
                numer = max(i for i in range(1, m//2+1) if gcd(i, m) == 1) if not delta else 1
                t = F(numer, m)
                chosen.append(t)
                maximum = (1-2*delta)/m
                distance, d = nearest(t, gaps)
                test(case, "optimum", distance == F(1, m) and distance-2*delta*t == maximum)
                success = int(F(4*m, 512)+2*delta < 1)
                expected = (*case, m, maximum, t, d, success)
                test(case, "row", next(rows) == list(map(str, expected)))
                prediction = delta == 0 or (delta == F(1, 4) and n <= 63+goal)
                test(case, "threshold", success == prediction, True)
                if details:
                    print(*expected)
            if n >= 7:
                test((n, goal), "steady spacing", chosen[0] > chosen[1], True)
            test((n, goal), "positive drift", chosen[1] == chosen[2], True)


def lifts(change, rate_allowance, eta):
    return [change+k for k in range(-2, 3) if abs(change+k) <= rate_allowance+2*eta]


def chain(sign, n, q, alpha, eta, depth):
    # Before the last split the left half contains the full pulse
    # and the right half has equal plateau readings. At the last
    # split the middle reading is exactly zero.
    start, end = -sign*F(1, 4), sign*F(1, 4)
    assert abs(start+sign*alpha/4) == abs(end-sign*alpha/4) == eta
    movement = F(0)
    allowance = F(n, q)
    for step in range(1, depth+1):
        assert lifts(end-start, allowance, eta) == [F(-1, 2), F(1, 2)]
        allowance /= 2
        midpoint = end if step < depth else F(0)
        outside = lifts(end-midpoint, allowance, eta)
        assert len(outside) == 1
        movement += outside[0]
        inside = lifts(midpoint-start, allowance, eta)
        if step == depth:
            assert len(inside) == 1
            movement += inside[0]
        else:
            assert len(inside) == 2
    assert movement == end-start
    return movement


def budgets(test, details):
    rows = read("budgets.csv", "N k alpha eta initial depth fixed dyadic extra selective recovered",
                32)
    for n in (4, 7, 20, 98):
        test(n, "opposite labels", (n in PRIMES) != (n-1 in PRIMES))
        q = 8*n
        for k in (2, 3, 4, 6, 8, 12, 16, 20):
            case = n, k
            alpha = F(3, 4*2**k)
            eta = F(1, 4)-alpha/4
            depth, full = 0, q
            while 2*n >= full*alpha:
                depth += 1
                full *= 2
            test(case, "adjacent dyadic levels", depth == k-1 and
                 F(n, full) < alpha/2 <= F(2*n, full))
            h = F(2, full)
            peak = F(6*n, 7)
            half_area = peak*h/16+peak*3*h/8
            test(case, "pulse", peak < n and half_area == alpha/4 and n*h == 2*alpha/3)
            changes = [chain(s, n, q, alpha, eta, depth) for s in (-1, 1)]
            recovered = n+(q//2)*sum(changes)
            test(case, "total turns", q % 2 == 0 and recovered == n)
            fixed = (q*2**k+2)//3
            test(case, "exact optimum", F(2*n, fixed) <= alpha < F(2*n, fixed-1))
            extra = q*depth
            cost = q+extra
            expected = (*case, alpha, eta, q, depth, fixed, full, extra, cost, recovered)
            test(case, "row", next(rows) == list(map(str, expected)))
            test(case, "selective comparison", cost > fixed if k <= 3 else cost < fixed, True)
            if k == 20:
                test(case, "largest ratio", fixed > 17000*cost, True)
            test(case, "full comparison", 2*fixed < 2*full <= 3*fixed, True)
            if details:
                print(*expected)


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

    cases(test, details)
    budgets(test, details)
    print("415 checked 582 two-site tests and 32 selective scans.")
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
