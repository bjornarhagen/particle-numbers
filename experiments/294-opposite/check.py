"""294. Verify integral enclosures by exact power series and check phase lifts."""
import argparse
import csv
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path


def rows(name, header):
    with Path(__file__).with_name(name).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == header.split()
        yield from table


def limits(s):
    # U'=K/2. Use exact common denominators for both series by Horner's rule.
    k = u = 0
    p, q = s.numerator, 16*s.denominator
    denominator = 1
    for j in reversed(range(300)):
        c = comb(2*j, j)**2
        # U_j = K_(j-1)/(2j), expressed over 16**j.
        a = 8*comb(2*j-2, j-1)**2 if j else 0
        if j:
            assert a % j == 0
        k = p*k + denominator*c
        u = p*u + denominator*(a//j if j else 0)
        denominator *= q
    denominator //= q
    k, u = Q(k, denominator), Q(u, denominator)
    tail = s**300/(1-s)
    # E = U+(1-s)K
    return (1-2*s+2*u/(k+tail), 1-2*s+2*(u+tail)/k, k*u, (k+tail)*(u+tail))


def thresholds(details):
    readings = rows("thresholds.csv", "noise s_low s_high B_low B_high")
    prev = 1
    for tau, row in zip((0, Q(1, 8), Q(1, 4), Q(1, 2)), readings, strict=True):
        noise, left, right, low, high = map(Q, row)
        assert noise == tau and 0 < left < right < Q(7, 8)
        assert (right-left)*10**10 == 1 and (left*10**10).denominator == 1
        c_low, _, b_low, _ = limits(left)
        _, c_high, _, b_high = limits(right)
        assert c_low > tau > c_high and low**2 < b_low < b_high < high**2
        assert 0 < low < high < prev and high-low <= Q(1, 10**7)
        prev = low
        if details:
            print("noise", tau, "B in", float(low), float(high))
        if tau == 0:
            assert Q(84, 100) < low and high < Q(85, 100)
            assert 2 < 4*low**2 and 4*high**2 < 3
    assert prev > Q(1, 2)
    for i, sign in [(84, 1), (85, 1), (86, -1)]:
        for length in (12, 13):
            value = sum(Q(-2*i*i, 10000)**j / factorial(j)**2 for j in range(length))
            assert sign*value > 0


def controls():
    table = rows("controls.csv", "pairs spacing error_over_pi gap_over_pi B_squared correct_of_16")
    total = 0
    for m in (1, 2, 3, 4, 8, 16, 64):
        for design in (["equal", "cluster"] if m > 1 else ["equal"]):
            for noise in (0, 1, 4):
                count, name, eta, gap, b2, score = next(table)
                assert (m, design, noise) == (int(count), name, Q(eta)*16)
                length = Q(1, m) if design == "equal" else Q(m+1, 2*m)
                assert Q(gap) == length
                # The transition covers (16-2*noise) units of pi/16.
                height = 8-noise
                assert Q(b2) == (2*height)**2/(1024*length)
                if design == "cluster":
                    assert Q(b2) < Q(m*height**2, 256)
                assert 4*16+height+noise == 5*16-height-noise == 4*16+8
                passed = 0
                for n in (4, 5):
                    for offset in (-height, height):
                        for code in range(4):
                            true = n*16000 + 999*offset
                            seq = [true + 1000*noise*(-1)**(code//2+(code%2)*j)
                                   for j in range(m)]
                            seq.append(32000*n-seq[0])
                            # Strict small steps ensure this is the unique
                            # lift from the indicated initial representative.
                            assert all(abs(x-y) < 16000 for x, y in zip(seq, seq[1:]))
                            passed += (seq[0]+seq[-1]) % 64000 == 32000*(n % 2)
                assert int(score) == passed == 16
                total += passed
    assert next(table, None) is None
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    thresholds(parser.parse_args().details)
    print("294 checked four boundaries, three sine signs and", controls(), "phase lifts")
