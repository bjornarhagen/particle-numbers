"""Quarter-lap marker. Exact rational calculations with guarded transcendentals."""

import csv
from fractions import Fraction as Q
from math import floor, factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASES = (10**10+2, 10**12, 10**16, 10**18)
COS = (1216551769, -277703047, 68527752, -3033167, -6830557, 2037167,
       316385, 135028, -56896, -266555, 37618, 84503)
R = Q(5, 2)
Z0 = sum(Q((-1)**i*c, 10**9*(2*i+1)) for i, c in enumerate(COS))*R/4
CASES = ((0, 0), (0, Q("-.208")), (0, Q(".208")), (Z0, 0), (-Z0, 0))
S = 10**155
GUARD = Q(1, 10**80)


def atan(n):
    return sum(Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(120))


def decay(x):
    term = total = S
    for j in range(1, 161):
        term = (-term*x)//j
        total += term
    assert 2**161*S < factorial(161)
    return Q(total, S)


# Alternating arctangent tails cost less than one grid unit. In exp(-T/2)
# at most 160 rounds cost one unit each, amplified by less than exp(2).
# Thus errors in PI,T,F are <10^-150. All other operations are rational.
PI = Q(((16*atan(5)-4*atan(239))*S)//1, S)
T = PI*R/2
F = decay(T/2)
KAPPA = 1+5*(1-F)/16-(-1+17*T/32-3*(1-F)/4)/2+Q(1, 16)


def quantize(x, scale=1):
    y = floor((x-GUARD)*scale)
    assert y == floor((x+GUARD)*scale)
    return y


def sign(x):
    assert abs(x) > GUARD
    return x > 0


def measure(n, typ, b):
    k = n/R
    shift, slope = CASES[typ]
    j = n//2 - int(typ == 4 and n % 2 == 0)
    heights = []
    for index, s in ((j, 1), (j+1, -1)):
        x = PI*(Q(n, 2)-index)+shift
        c = KAPPA+x*x/8-x*slope/2+Q(113*b*s, 1000)
        heights.append(F*(1+x/(2*k)+c/(k*k)))
    assert sign(heights[0]-F) and sign(F-heights[1])
    return j, heights


def read(pair):
    def value(h):
        w = h/F-1
        return w-w*w/2

    high, low = map(value, pair)
    d = high-low
    # Heights and v's have error <10^-146 from the bounds above.
    # d>10^-18. Dividing by d and using the inverse difference
    # formula leaves error <10^-104 in r,f and their comparisons.
    assert d > Q(1, 10**18)
    r, f = PI/(2*d), high/d
    a = max(10**10, -quantize(-R*(r-Q(".3954"))))
    z = quantize(R*(r+Q(".3954")))
    hits, scores = [], []
    for N in range(a, z+1):
        u = max(0, abs(r-N/R)-Q(".1454"))
        bound = T/4-2*(Q(".25")+u)**2-Q(".010999")
        x = f-Q(N % 2, 2)
        dist = PI*abs(x-floor(x+Q(1, 2)))
        scores.append((dist, N))
        if sign(bound-dist):
            hits.append(N)
    assert len(hits) == 1
    if len(scores) == 2:
        assert abs(scores[0][0]-scores[1][0]) > GUARD
    return (r, a, z, hits[0], quantize(R*r+Q(1, 2)), min(scores)[1])


def tests():
    for base in BASES:
        for n in (base, base+1):
            for typ in range(len(CASES)):
                for b in (-1, 0, 1):
                    j, pair = measure(n, typ, b)
                    r, *answers = read(pair)
                    yield (n, typ, b, j, *(quantize(x, 10**44) for x in pair),
                           quantize(R*r-n, 10**9), *answers)


def controls():
    for n in BASES:
        k = n/R
        pair = []
        for x in (PI/4, -3*PI/4):
            moments = []
            for s in (0, 1):
                term = KAPPA+x*x/8+((-1)**s*PI/20-x*s/R)/2
                moments.append(F*(1+x/(2*k)+term/(k*k)))
            assert abs(moments[0]-moments[1])*k*k/2 == F*PI/20
            pair.append(sum(moments)/2)
        costs = [(n+s)**2*F*(PI/20+Q(".0001"))/(k*k) for s in (0, 1)]
        assert sign(pair[0]-F) and sign(F-pair[1])
        yield (n, *(quantize(h, 10**44) for h in pair),
               *(-quantize(-x, 10**9) for x in costs),
               *(int(sign(Q(".14")-x)) for x in costs))


def write(name, header, data):
    with (HERE/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)
    print(name, len(data), "rows")


if __name__ == "__main__":
    rows = list(tests())
    write("tests.csv", "n case b j h l spacing first last answer rounding phase", rows)
    print("misses for full, rounding, phase", [sum(r[0] != r[i] for r in rows)
                                               for i in (9, 10, 11)])
    write("controls.csv", "n h l cost0 cost1 admits0 admits1", list(controls()))
