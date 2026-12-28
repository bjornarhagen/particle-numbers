"""Replay both probability vectors and derive payoffs from all fresh inputs."""

import argparse
import csv
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
Q = 4000
SIDE = 2*Q+1
POLICIES = ((-1, -1, -1, 0, 1, 1, 1), (-1, -1, 0, 1, 1, 1, 1))
BUDGET = ((0, 0), (1, 2), (11, 12), (42, 40), (52, 50), (1, 2))


def payoffs(law):
    even = low = high = both = either = 0
    for q, weight in law.items():
        for s in (-1, 0, 1):
            d = s-q
            even += weight*(d % 2 == 0)
            a, b = (labels[d+3] == s for labels in POLICIES)
            low += weight*a
            high += weight*b
            both += weight*(a and b)
            either += weight*(a or b)
    assert even in (72, 48)
    return even//24, (low, high, both, either)


EVEN_A, REWARD_A = payoffs({0: 6, -1: 16, 1: 16, -2: 1, 2: 1})
EVEN_B, REWARD_B = payoffs({0: 24, -1: 4, 1: 4, -2: 4, 2: 4})


def rounded(x):
    q, r = divmod(x, 20)
    return q+int(r > 10 or (r == 10 and x > 0))


# Preimages under each of the two rounded affine maps.
REVERSE = [[] for _ in range(SIDE)]
for i in range(-Q, Q+1):
    for bit in (-1, 1):
        target = Q+rounded(i*19+bit*Q)
        REVERSE[target].append((Q+i, EVEN_A if bit > 0 else 5-EVEN_A,
                                EVEN_B if bit > 0 else 5-EVEN_B))


def update(a, b, h):
    result_a = [0]*SIDE
    result_b = [0]*SIDE
    for j, parents in enumerate(REVERSE):
        p = q = 0
        for k, x, y in parents:
            p += x*a[k]
            q += y*b[k]
        result_a[j] = 100*p+h*(q-p)
        result_b[j] = 100*q+h*(p-q)
    return result_a, result_b


def classify(weights, reach, rewards):
    def boundary(low):
        # Compare signed grid index against 1/8 ± reach by binary search.
        x, y = 0, SIDE
        while x < y:
            mid = (x+y)//2
            value = (8*(mid-Q)-Q)*reach.denominator
            limit = 8*Q*reach.numerator
            before = value < -limit if low else value <= limit
            if before:
                x = mid+1
            else:
                y = mid
        return x

    left, right = boundary(True), boundary(False)
    lo, hi = sum(weights[:left]), sum(weights[right:])
    uncertain = sum(weights[left:right])
    p, q, a, b = rewards
    fixed = lo*p+hi*q
    return lo, hi, fixed+uncertain*a, fixed+uncertain*b


def verify_file(name, hazards, details):
    keys = [*product(hazards, range(129) if not hazards[0] else (32, 64, 96, 128), range(6))]
    saved = {}
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == "H n budget den lowA highA lowB highB lower upper".split()
        for key, row in zip(keys, reader, strict=True):
            assert tuple(map(int, row[:3])) == key and len(row) == 10
            saved[key] = tuple(map(int, row[3:]))
    for h in hazards:
        a, b = [0]*SIDE, [0]*SIDE
        a[Q] = b[Q] = den = 1
        radii = [Fraction(1)]*6
        first = {}
        for n in range(129):
            if n:
                den *= 500
                a, b = update(a, b, h)
            assert sum(a) == sum(b) == den
            assert a == b[::-1]
            for j, (read, write) in enumerate(BUDGET):
                assert 16*read < 1000
                if n:
                    kick = 5*Fraction(write, 1000)**2
                    radii[j] = ((19*radii[j]+kick)/20+Fraction(1, 2*Q)
                                + (Fraction(1, 512) if j == 5 else 0))
                if (h, n, j) not in saved:
                    continue
                reach = radii[j]+Fraction(read, 500)
                x, y, low, high = classify(a, reach, REWARD_A)
                u, v, left, right = classify(b, reach, REWARD_B)
                expected = (den, x, y, u, v, low+left, high+right)
                assert saved[h, n, j] == expected, (h, n, j)
                if low+left > 140*den:
                    first.setdefault(j, n)
                if details and n == 128:
                    print(h, j, "bounds", (low+left)/(240*den), (high+right)/(240*den))
        if details:
            print("H", h, "first certified rows by budget", first)
    return len(saved)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    detail = parser.parse_args().details
    n = verify_file("tests.csv", [0], detail)
    c = verify_file("controls.csv", [2, 10, 50], detail)
    print("655 verified", n, "fixed and", c, "switching bounds")
