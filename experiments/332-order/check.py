"""Independent signed-grid reconstruction, binomial tails and piecewise phase integral."""
import argparse
import csv
from fractions import Fraction as F
from functools import cache
from math import comb, factorial
from pathlib import Path


BASE = Path(__file__).resolve().parent
S = 1 << 100
RANGES = [*range(1, 9), 15, 16, 31, 32, 63, 64, 127, 128, 255, 256, 511]


def read(filename, fields):
    with (BASE / filename).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == fields.split()
        return list(rows)


def stored(v, lo, hi):
    assert lo <= hi
    # An exact halfway value rounds toward the higher millionth.
    assert 2*int(v)-1 <= 2*10**6*lo <= 2*10**6*hi < 2*int(v)+1


def arctangent(d):
    a = F(0)
    for i in range(79, -1, -1):
        a = F(1, 2*i+1)-a/d**2
    return a/d


def pi_floor():
    lower = 4*(arctangent(2)+arctangent(3))
    upper = lower+4*(F(1, 161*2**161)+F(1, 161*3**161))
    p = lower*S//1
    assert 3*S < p < S*upper < p+2
    return p


PI = pi_floor()


@cache
def polynomial(a):
    # 60! S^60 times Taylor at i*a/S, by Horner's rule. The Taylor
    # remainder costs <1/S. Rounding each component costs at most 1/S.
    assert 0 <= a < 2*S and S*2**61 < factorial(61)
    x, y, scale = 1, 0, 1
    for degree in range(60, 0, -1):
        scale *= S*degree
        x, y = scale-a*y, a*x
    return x*S//scale, y*S//scale


def grid(m):
    # The reduced angle error is <2/S, so each component error <4/S.
    circle = []
    for index in range(4*m):
        quadrant, part = divmod(index, m)
        x, y = polynomial(PI*part//(2*m))
        circle.append(((x, y), (-y, x), (-x, -y), (y, -x))[quadrant])
    return circle


def check_grid(n, row, circle):
    m = n+1
    r = m//2
    assert row[:2] == [n, r]
    angles = list(range(2, 2*m, 4))
    assert len(angles) == r
    si = [v for _, v in circle]
    # Weight and dual coefficient errors are each <10/S by summing
    # at most m−1 or m/2 component errors before one division.
    weights = [2*sum(si[j*k % (4*m)] for k in range(1, m))//m for j in angles]
    assert all(10 < v <= 2*S for v in weights)
    coeff = []
    for k in range(1, m):
        col = [si[j*k % (4*m)] for j in angles]
        c = 4*(m-k)*sum(col)//(m*m)
        assert (c > 10) if r*k % m else abs(c) <= 10
        coeff.append(c)
    w = sum(coeff)
    assert abs(sum(weights)-w) < 20*m
    # For both primal and dual products use |coefficient|≤2 and
    # |sin|≤1. Total numerical error <32m/S including rounding.
    assert max(map(abs, coeff)) <= 2*S
    for k in range(-m-1, m+2):
        response = sum(v*si[k*j % (4*m)] for j, v in zip(angles, weights, strict=True))
        goal = (-1 if k < 0 else 1) * (1 if abs(k) < m else 0 if abs(k) == m else -1)
        if not k:
            goal = 0
        assert (abs(response-goal*S*S)+32*m*S)*10**12 < S*S
    for j in range(2, 4*m, 4):
        dual = sum(v*si[j*k % (4*m)] for k, v in enumerate(coeff, 1))
        sign = (j < 2*m)-(j > 2*m)
        assert (abs(dual-sign*S*S)+32*m*S)*10**12 < S*S
    g = sum(v*abs(circle[j][0]) for v, j in zip(weights, angles, strict=True))//S
    error = 32*m
    if n == 1:
        assert abs(w-S) <= error and abs(g) <= error
        w, g, error = S, 0, 0
    assert w-error >= S and g+error <= w-error and g-error >= w+error-S
    lo, hi = F(w-error, S), F(w+error, S)
    stored(row[2], lo, hi)
    stored(row[3], 1/(2*hi), 1/(2*lo))
    stored(row[4], F(g-error, S), F(g+error, S))
    return weights, lo, hi, g


def decision(lo, hi):
    if 2*hi < -1:
        return -1
    if 2*lo > 1:
        return 1
    assert -1 <= 2*lo and 2*hi <= 1
    return 0


def placement(n, lo, hi, g, saved, misses):
    for scale in (F(2, 5), F(3, 4)):
        a = S*scale/hi//1
        co, si = polynomial(a)
        # Both components have error below d in fixed-point units.
        d = 3+(S*scale/lo-a)//1
        score = F(co*S-g*si, S*S)
        radius = F((S+abs(g))*d+32*(n+1)*S, S*S)
        label = decision(score-radius, score+radius)
        if scale < F(1, 2):
            assert label == 1
        else:
            stored(saved, score-radius, score+radius)
            if (label == 1) != (n == 1):
                misses.append((n, "placement", label))


@cache
def coefficients(k, cut):
    return [(-1)**(j-cut)*comb(k, j)*comb(j-1, cut-1) for j in range(k, cut-1, -1)]


def probability(k, cut, p):
    # The tail starts at power cut. Evaluate its polynomial without
    # cancellation error, using shifts for the dyadic denominator.
    assert 0 <= p <= 1 and 1 <= cut <= k
    a = p.numerator
    bits = p.denominator.bit_length()-1
    assert 1 << bits == p.denominator
    value = 0
    for power, c in enumerate(coefficients(k, cut)):
        value = value*a+(c << (power*bits))
    return F(value*a**cut, 1 << (k*bits))


def noise(n, k, lo, hi, saved, misses):
    unit = 1 << 57
    p = F((1+1/hi)*unit//2, unit)
    q = F(-(-(1+1/lo)*unit//2), unit)
    assert F(1, 2) < p <= q <= 1 and q-p <= F(2, unit)
    # Require the same threshold class throughout the weight interval.
    labels = []
    for count in range(k+1):
        value = F(2*count-k, k)
        labels.append(decision(min(value*lo, value*hi), max(value*lo, value*hi)))
    assert labels == [-v for v in reversed(labels)]
    cut = labels.index(1)
    assert labels == sorted(labels)
    fair = F(1, 2)
    tie = probability(k, k+1-cut, fair)-probability(k, cut, fair)
    lower, upper = probability(k, cut, p), probability(k, cut, q)
    assert 0 <= tie <= 1 and 0 <= lower <= upper <= 1
    assert upper-lower <= k*(q-p)
    assert k*(1-tie) <= 4*lo*lo and k*(1-lower) <= 4*(lo*lo-1)
    stored(saved[0], lo*lo/k, hi*hi/k)
    stored(saved[1], tie, tie)
    stored(saved[2], lower, upper)
    if tie > upper:
        misses.append((n, k, "tie easier"))
    else:
        assert tie <= lower
    if n == 511 and k == 9 and min(tie, upper) >= F(1, 2):
        assert min(tie, lower) >= F(1, 2)
        misses.append((n, k, "worst >= 50%"))
    if n == 511 and k == 961 and min(tie, lower) <= F(99, 100):
        assert min(tie, upper) <= F(99, 100)
        misses.append((n, k, "worst <= 99%"))


def compare_phases(m, weights, circle, r, saved):
    def phase(t):
        base = t//1
        u = t-base
        return base-u+2*min(u/r, 1)

    def point(t):
        index = t*4*m
        assert index == int(index)
        return circle[int(index) % (4*m)]

    total = F(0)
    for j, w in enumerate(weights):
        lag = F(2*j+1, 2*m)
        knots = sorted({F(0), 1-lag, r, (r-lag) % 1, F(1)})
        differences = [phase(t+lag)-phase(t) for t in knots]
        corr = F(0)
        for i in range(len(knots)-1):
            width = knots[i+1]-knots[i]
            start, end = differences[i:i+2]
            if start == end:
                corr += width*F(point(start)[1], S)
            else:
                slope = (end-start)/width
                assert abs(slope) == 2/r
                corr += (point(start)[0]-point(end)[0])/(2*PI*slope)
        total += F(w, S)*corr
    # Each of at most four segments costs <4/S for either the
    # constant integrand or the cosine difference divided by
    # 2π times a slope ≥4. Each weight error is <10/S.
    error = F(64*m, S)
    power = (1-r)**2
    assert F(saved[0]) == power
    stored(saved[1], total-error, total+error)
    label = decision(total-error, total+error)
    assert label == int(saved[2])
    if r <= F(1, 8):
        assert 4*power > 3 and label == -1
        assert total-error >= -1 and total+error <= 1-2*power
    return label


def check(details):
    rows = read("weights.csv", "N sites weight6 threshold6 G6 misplaced6")
    errors = read("errors.csv", "N K mse6 equal6 order6")
    phases = read("distortion.csv", "N width power score6 answer")
    assert len(rows) == 19 and len(errors) == 76 and len(phases) == 30
    instruments = {int(row[0]): list(map(int, row)) for row in rows}
    results = {(int(n), int(k)): vals for n, k, *vals in errors}
    shapes = {(int(n), F(r)): vals for n, r, *vals in phases}
    misses = []
    half_tie = False
    for n in RANGES:
        row = instruments.pop(n)
        circle = grid(n+1)
        weights, lo, hi, g = check_grid(n, row, circle)
        placement(n, lo, hi, g, row[-1], misses)
        for k in (9, 49, 225, 961):
            noise(n, k, lo, hi, results.pop((n, k)), misses)
        if n in (3, 7, 15, 31, 63, 127):
            for j in range(1, 6):
                r = F(1, 1 << j)
                label = compare_phases(n+1, weights, circle, r, shapes.pop((n, r)))
                if j == 1 and not label:
                    half_tie = True
                if j == 2 and label != -1:
                    misses.append((n, "quarter arc", label))
        if details:
            print("332 range", n, "sites", row[1], "weight and error limit in millionths", row[2:4])
    assert not instruments and not results and not shapes
    if not half_tie:
        misses.append("no tie at half arc")
    return misses


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    failures = check(parser.parse_args().details)
    print("332 verified 19 ranges, 76 independent-shot cases and 30 distorted inputs. Misses", failures)
