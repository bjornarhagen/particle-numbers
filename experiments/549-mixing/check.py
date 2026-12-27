"""Independent power series in physical time on unrestricted Fourier modes."""

import argparse
import csv
from collections import defaultdict
from math import cos, floor, fsum, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def polynomial_add_product(out, a, b, conjugate=False):
    # Fourier coefficients are real. Conjugation therefore negates the index.
    for i, x in a.items():
        for j, y in b.items():
            out[i-j if conjugate else i+j] += x*y


def series(u, velocity, nonlinear):
    terms = [u, velocity]
    squares = []
    for k in range(5):
        force = defaultdict(float)
        if nonlinear:
            square = defaultdict(float)
            for r in range(k+1):
                polynomial_add_product(square, terms[r], terms[k-r])
            squares.append(square)
            for r in range(k+1):
                polynomial_add_product(force, squares[r], terms[k-r], True)
        next_term = {}
        for j in terms[k].keys() | terms[k+1].keys() | force.keys():
            linear = (1-4*j*j/25)*terms[k].get(j, 0.)
            damping = (k+1)*terms[k+1].get(j, 0.)/2
            value = (linear-damping-force.get(j, 0.))/((k+2)*(k+1))
            if value:
                next_term[j] = value
        terms.append(next_term)
    return terms


def evaluate(coefficients, t):
    values = defaultdict(float)
    for power, term in enumerate(coefficients):
        for j, val in term.items():
            values[j] += t**power*val
    return values


def read_rounded(values, size, gain):
    # This control has period 2π/size. Read one period directly.
    assert all(n % size == 0 for n in values)
    samples = []
    for j in range(32):
        phases = [(tau*((n//size*j) % 32)/32, v) for n, v in values.items()]
        a = fsum(v*cos(t) for t, v in phases)
        b = fsum(v*sin(t) for t, v in phases)
        samples.append((floor(2**24*a+.5), floor(2**24*b+.5)))
    results = []
    for r in range(2*size-1):
        if r % size:
            results.append(0.)
        else:
            # The repeated samples cancel for every other r.
            def projection(j, x, y):
                a = tau*((j*(10+r//size)) % 32)/32
                return x*cos(a)+y*sin(a)

            coef = fsum(projection(j, x, y) for j, (x, y) in enumerate(samples))
            results.append(-coef/(32*2**24*gain))
    return results


def trial(size, kind, sign, control=0):
    patterns = (([1]+[0]*(size-1), [1]+[0]*(size-1)),
                ([1]*size, [1]*size),
                (([1, -1]*size)[:size], [1]*size),
                (([-1, 0, 1]*size)[:size], ([1, 1, 0]*size)[:size]))
    a, b = patterns[kind]
    reference = [sum(a[i]*b[j-i] for i in range(max(0, j-size+1), min(j+1, size)))
                 for j in range(2*size-1)]
    when = (128*size+sign)/(16384*size**3)
    gain = 1/(16384*size**6)
    sites = size*(16 if control == 3 else 32)
    f = {} if control == 1 else {0: 1.}
    for tag, vector in ((2, a), (8, b)):
        for j, value in enumerate(vector):
            if value:
                f[tag*size+j] = value/size
    velocity = {j: -5*x/4 for j, x in f.items()}
    if sign:
        f[10*size] = sign*gain/32
    terms = series(f, velocity, control != 2)
    if sign == control == 0:
        # The second series coefficient is half the initial acceleration.
        assert all(terms[2].get(10*size+j, 0)*size**2 == -c
                   for j, c in enumerate(reference))
    results = []
    for order in (4, 6):
        values = evaluate(terms[:order+1], when)
        if control == 5:
            results.append(read_rounded(values, size, gain))
        else:
            obs = [0.]*(2*size-1)
            for n, x in values.items():
                r = n % sites - 10*size
                if 0 <= r < len(obs):
                    obs[r] -= x*cos(n*sign*gain/(1024*size))/gain
            obs[0] -= .75 if control == 4 else sign/8
            results.append(obs)
    low, high = results
    seq = [floor(x+.5) for x in high]
    if control == 5:
        assert seq == [floor(x+.5) for x in low]
        change = 0.
    else:
        change = max(abs(x-y) for x, y in zip(low, high))
    misses = sum(x != y for x, y in zip(reference, seq))
    err = max(abs(x-y) for x, y in zip(reference, high))
    return seq, misses, err, change, sites


def verify_table(filename, header, expected):
    with (ROOT/filename).open(newline="") as handle:
        rows = csv.reader(handle)
        assert next(rows) == header.split()
        actual = [tuple(map(int, row)) for row in rows]
    for x, y in zip(actual, expected, strict=True):
        assert x == y, (x, y)
    print(filename, len(actual))


def replay(verbose):
    tests, controls, predictions = [], [], []
    error = change = 0.
    for q in range(1, 6):
        size = 2**q
        p = 0
        while sqrt(.5)/2**p > 1/(131072*size**6):
            p += 1
        m = 2*size
        fft = m + 3*sum(m//2 for _ in range(q+1))
        for pair in range(4):
            for sign in (0, -1, 1):
                d, miss, e, delta, sites = trial(size, pair, sign)
                change, error = max(change, delta), max(error, e)
                tests.append((size, pair, sign, sites, p, size*size, fft,
                              d[0], d[size-1], d[-1], miss, floor(e*10000+.5)))
                if verbose:
                    print(size, pair, sign, miss, e, delta)
                if miss or e >= .45:
                    predictions.append(tests[-1])
        for code in range(1, 6):
            d, miss, e, delta, sites = trial(size, 0, 0, code)
            change = max(change, delta)
            controls.append((size, code, sites, d[0], miss))
            if code < 5 and d[0] != (0, 0, 2, 0)[code-1]:
                predictions.append(controls[-1])
            if code == 5 and ((size == 2 and d[0] != 1) or (size == 32 and d[0] == 1)):
                predictions.append(controls[-1])
    assert change < 5e-6 and len(tests) == 60 and len(controls) == 25
    print("largest change", change, "largest trial error", error)
    if error <= .15:
        predictions.append("maximum at most .15")
    print("missed predictions", predictions)
    verify_table("tests.csv", "L pair sign sites frac direct fft first middle last miss error", tests)
    verify_table("controls.csv", "L code sites first miss", controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    replay(parser.parse_args().details)
