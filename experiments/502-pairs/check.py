"""Verify both tables by Fourier recurrence and integer polynomial bounds."""

import argparse
import csv
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
N = 2048
UNIT = 10**9
CASES = ((0, 48, 80, -210, -60), (48, 86, 245, 0, -95), (86, 100, 245, 0, 0))


def margins():
    # All intervals meet and cover [0,1] in the cosine coordinate.
    left = 0
    for start, end, *_ in CASES:
        assert start == left < end <= 100
        left = end
    assert left == 100
    gap = 2*(Q(".202")-Q(".2"))
    assert Q(".000345") < Q(".0005")
    assert gap*Q("1.35") > Q(114, 2000000)
    assert gap*Q("1.2")*Q("2.25") > Q(128, 1000000)
    assert gap > 20*Q(".000002")
    assert 1+Q(".4")/400000000000 < Q("1.00001")
    assert 2 > Q("1.99")*Q("1.00001")**3
    assert gap*Q("1.99")*149980000 > 440000
    h = Q(".00000251")
    assert h*400000 > 1 and 37*h < Q(".00024")*Q("3.14")/8
    e, H, D = Q(".00024"), Q("1.32"), Q("1.63")
    residual = (2*e+(H*Q("1.53")+D*(Q("1.1")+e))*h+H*(Q("1.1")+e)*h*h)
    r, d = Q(".00050"), Q("1.62")
    assert residual < r*Q(".99999")
    assert (r+H*(H+r)*h/d)/(d-(H+r)*h) < Q(".00032") < gap/2
    assert gap*Q("1.55") > Q(2200, 400000)


def shapes(coeff):
    # Write the j-th derivative as i^j exp(i lambda psi) times
    # a series in lambda^l exp(i m theta). Differentiate directly.
    d = {sign*j: a/2 for j, a in enumerate(coeff[1:], 1)
         for sign in (-1, 1) if a}
    terms = {(0, 0): Q(1)}
    for j in range(1, 5):
        nxt = {}
        for (l, m), u in terms.items():
            nxt[l, m] = nxt.get((l, m), 0)+u*m*Q(2, 5)
            for h, v in d.items():
                nxt[l+1, m+h] = nxt.get((l+1, m+h), 0)+u*v
        terms = {key: v for key, v in nxt.items() if v}
        for k in range(1, j+1):
            vect = {}
            for (l, m), u in terms.items():
                if l <= k:
                    vect[m] = vect.get(m, 0)+u*comb(k, l)/comb(j, l)
            # Square the norm and combine the two signs into cosine.
            out = {}
            for m, u in vect.items():
                for r, v in vect.items():
                    h = abs(m-r)
                    out[h] = out.get(h, 0)+u*v
            last = max((h for h, v in out.items() if v), default=0)
            yield j, k, [out.get(h, Q(0)) for h in range(last+1)]


def lattice(a, b):
    den = lcm(*(x.denominator for x in a))
    return [int(x*den)*b**(len(a)-1-j) for j, x in enumerate(a)], den*b**(len(a)-1)


def grid(a, left, right, base, sign):
    # sign=1 for the upper bound and -1 for the lower bound.
    weights, den = lattice(a, base*N)
    top = None
    b2 = (base*N)**2
    for t in range(left*N, right*N+1, right-left):
        p, q = 0, 1
        val = weights[0]
        for j in range(1, len(weights)):
            p, q = q, t if j == 1 else 2*t*q-b2*p
            val += weights[j]*q
        if top is None or sign*val > top:
            top = sign*val
    # |T_j''| <= j^4 by differentiating the cosine sum for T_j'.
    # Linear interpolation costs at most max |f''| times gap^2/8.
    error = sum(abs(x)*j**4 for j, x in enumerate(a))*(right-left)**2/(8*b2)
    return sign*(Q(top, den)+error)


def control_rows():
    for lo, hi, a, b, c in CASES:
        d = [Q(0), Q(a, 1000), Q(b, 1000), Q(c, 1000)]
        low = grid(d, lo, hi, 100, -1)*UNIT//1
        for j, k, poly in shapes(d):
            high = -((-grid(poly, -1, 1, 1, 1)*UNIT)//1)
            passed = int(low > 202000000 and high < 62500000)
            yield lo, hi, a, b, c, j, k, low, high, passed


def polynomial(a):
    # T_0=1, T_1=z and T_j=2z T_{j-1}-T_{j-2}.
    weights, den = lattice(a, 1)
    n = len(a)-1
    coeff = [0]*(n+1)
    last, current = [], [1]
    for j, weight in enumerate(weights):
        for i, adder in enumerate(current):
            coeff[i] += weight*adder
        nxt = [0]+[2*v for v in current]
        if j == 0:
            nxt = [0, 1]
        else:
            for i, v in enumerate(last):
                nxt[i] -= v
        last, current = current, nxt
    while len(coeff) > 1 and not coeff[-1]:
        coeff.pop()
    return coeff, den


def bernstein(a, start, end, base):
    # Recover the first table independently. For each interval
    # [t/base,(t+1)/base] expand about its own left endpoint.
    coeff, den = polynomial(a)
    n = len(coeff)-1
    common = lcm(*(comb(n, j) for j in range(n+1)))
    for t in range(start, end):
        sums = [sum(v*comb(i, j)*t**(i-j)*base**(n-i)
                    for i, v in enumerate(coeff) if i >= j)
                for j in range(n+1)]
        for i in range(n+1):
            value = sum(sums[j]*comb(i, j)*(common//comb(n, j)) for j in range(i+1))
            yield Q(value, den*base**n*common)


def test_rows():
    for lo, hi, a, b, c in CASES:
        d = [Q(0), Q(a, 1000), Q(b, 1000), Q(c, 1000)]
        # Substitute (lo+(hi-lo)t)/100 before recovering the
        # degree-specific Bernstein representation on [0,1].
        coeff, den = polynomial(d)
        n = len(coeff)-1
        power = [sum(Q(v*comb(i, j)*lo**(i-j)*(hi-lo)**j, den*100**i)
                     for i, v in enumerate(coeff) if i >= j) for j in range(n+1)]
        low = min(sum(power[j]*comb(i, j)/comb(n, j) for j in range(i+1))
                  for i in range(n+1))*UNIT//1
        for j, k, poly in shapes(d):
            high = -((-max(bernstein(poly, -16, 16, 16))*UNIT)//1)
            passed = int(low > 202000000 and high < 62500000)
            yield lo, hi, a, b, c, j, k, low, high, passed


def replay(file, expected, verbose):
    with (HERE/file).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == [
            "lo_pct", "hi_pct", "b1_milli", "b2_milli", "b3_milli", "order",
            "index", "slope_lower_nano", "norm2_upper_nano", "passed"]
        rows = [tuple(map(int, row)) for row in reader]
    generated = list(expected)
    assert len(rows) == len(generated) == 30
    for actual, wanted in zip(rows, generated):
        assert actual == wanted, (actual, wanted)
        assert actual[-1] == 1
        if verbose:
            print(file, *actual)
    print("502", file, len(rows), "bounds checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    replay("tests.csv", test_rows(), args.details)
    replay("controls.csv", control_rows(), args.details)
