"""411. Replay both instruments and independently certify the root brackets."""
import argparse
import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path


BASE = Path(__file__).resolve().parent
RANGE = range(2, 101)
PRIMES = set(RANGE)-{i*j for i in RANGE for j in RANGE}
ROOT_UNIT = 10**11


def load(name, columns):
    with (BASE/name).open(newline="") as stream:
        rows = list(csv.reader(stream))
    assert rows[0] == columns.split() and len(rows) == 5
    for m, row in zip((4, 7, 8, 10), rows[1:]):
        data = tuple(map(int, row))
        assert len(data) == len(rows[0]) and m == data[0]
        assert row == list(map(str, data))
        yield data


def square(poly):
    result = [0]*(2*len(poly)-1)
    for i, a in enumerate(poly):
        for k, b in enumerate(poly):
            result[i+k] += a*b
    return result


def coefficients(size, m):
    poly = [0]*(size+1)
    poly[0] = 1
    for i in range(1, m+1):
        poly[i*i] = 2
    h = square(square(poly))
    cap = sum(h)+24
    h[2] -= 24
    k = (size-1)//2
    for i in range(2*k+1):
        term = 16*(1+k-abs(i-k))
        cap += term
        h[2*i+1] -= term
    assert cap == (2*m+1)**4+16*(k+1)**2+24
    return h, cap


def alpha(v, p):
    assert p >= 49 and p*v < 1
    upper = sum(comb(p, i)*(-v)**i for i in range(49))
    return upper-comb(p, 49)*v**49, upper


def spectrum(j, n):
    # Solve for the coefficient at j-1 after a complete cyclic pass.
    a = F(1, 3)
    rhs = [F(0)]*j
    rhs[n] = 1
    rhs[n-1] = -a
    slope, constant = F(1), F(0)
    for y in rhs:
        slope, constant = a*slope, y+a*constant
    last = constant/(1-slope)
    output = []
    value = last
    for y in rhs:
        value = y+a*value
        output.append(value)
    assert value == last and sum(x*x for x in output) == 1
    return list(map(abs, output))


def floors(m, size, selected, exposure, stored, test):
    low, high = exposure
    threshold = F(9, 16)**2
    ea, ep = F(1, 32), F(1, 64)

    def on(x):
        return x > ea and (x-ea)**2 > threshold+ep

    def off(x):
        return (x+ea)**2 < threshold-ep

    strongest, weakest = F(0), F(1)
    first = None
    for n in range(1, size+1):
        case = m, n
        values = spectrum(4*size, n)
        main = values[n]
        side = max(values[:n]+values[n+1:])
        test(case, "plain", main > side and on(main) and off(side))
        test(case, "side", side <= F(1, 3))
        chosen = max(values[k] for k in selected)
        if n == 1:
            first = main
            test(case, "gain dominates sides", low*first > F(1, 3))
        test(case, "peak", main == first)
        if n in PRIMES:
            test(case, "both filters pass", n in selected and chosen == main and on(main))
            weakest = min(weakest, chosen)
        else:
            # All side gains are at most one. The central gain is
            # at most alpha, and exactly alpha on the first input.
            test(case, "both filters reject", off(chosen) and off(max(side, main*high)))
            strongest = max(strongest, chosen)
    for label, scaled, (a, b) in zip(
            ("prime", "explicit", "repeated"), stored,
            ((weakest, weakest), (strongest, strongest), (first*low, first*high))):
        test(m, label+" floor", scaled <= a*10**9 <= b*10**9 < scaled+1)
    test(m, "prime minimum", stored[0] > 880_000_000, True)
    test(m, "mask maximum", stored[1] < 340_000_000, True)
    test(m, "repetition maximum", 430_000_000 < stored[2] < 450_000_000, True)


def costs(row, test):
    m, n, j, c, count, p, bank, conv, *tail = row
    assert n == m*m and j == 4*n
    h, cap = coefficients(n, m)
    test(m, "reference size", cap == c and sum(abs(v) for v in h) <= cap)
    test(m, "count one", h[1] == -8)
    selected = []
    for k in range(1, n+1):
        gain = 1-F(h[k]**2, cap**2)
        if abs(h[k]) < 4:
            selected.append(k)
        if k in PRIMES:
            test((m, k), "prime gain", gain == 1 and k in selected)
        else:
            test((m, k), "nonprime gain", 0 <= gain <= 1-F(64, cap**2)
                 and (k == 1 or h[k] >= 24) and k not in selected)
    test(m, "mask size", len(selected) == count)
    v = F(64, cap**2)
    exposure = alpha(v, p)
    test(m, "first repeat", exposure[1] <= F(1, 2) < alpha(v, p-1)[0])
    test(m, "remaining amplitude", exposure[0] > (1-v)/2 > F(49, 100))
    test(m, "bank and repeats", bank == n*j and conv == 2*p*j**2)
    limits = (F(1, 1024*(n+1)), F(1, 512*p), F(1, 128*p))
    for slot, (bits, limit) in enumerate(zip(tail[:3], limits)):
        test((m, slot), "adjacent bits", 1 <= limit*(1 << bits) < 2)
    tolerance = limits[0]*8*(n+1)+p*(3*limits[1]+limits[2])+F(1, 128)
    test(m, "power allowance", tolerance < F(1, 32) and
         (F(127, 200)-F(1, 32))**2 > F(9, 16)**2+F(1, 64) and
         (F(501, 1000)+F(1, 32))**2 < F(9, 16)**2-F(1, 64))
    pi_max = F(22, 7)
    test(m, "central lower", 2/pi_max-(pi_max/j)**2/3 > F(127, 200))
    test(m, "nearest upper", (2-(pi_max/j)**2)*501 > 1000)
    test(m, "farther upper", F(3, 8) < F(38, 100)*(1-(16*pi_max/(5*j))**2/6))
    floors(m, n, selected, exposure, tail[3:], test)
    test(m, "product ratio", conv > bank*10**6, True)
    if m == 10:
        test(m, "repeats", p > 500_000_000, True)
        test(m, "convolution products", conv > 10**14, True)
        test(m, "reference bits", tail[1] >= 35, True)
        test(m, "pass bits", tail[2] >= 35, True)
        test(m, "selected fraction", 5*count > n, True)


def pi_interval():
    lo, hi = F(0), F(0)
    for n in (2, 3):
        total = sum(F(4*(-1)**i, n**(2*i+1)*(2*i+1)) for i in range(128))
        lo += total
        hi += total+F(4, n**257*257)
    scale = 1 << 150
    pi = F(lo*scale//1, scale), F(-(-hi*scale//1), scale)
    assert F(157, 50) < pi[0] < pi[1] < F(22, 7)
    return pi


def trig(x, cosine):
    assert 0 <= x < 1
    degree = 0 if cosine else 1
    term = F(1) if cosine else x
    total = term
    for k in range(1, 17):
        term *= -x*x/((degree+1)*(degree+2))
        degree += 2
        if k < 16:
            total += term
    return total, total+term


def sign(index, pi, j, kind):
    d = F(index, ROOT_UNIT)
    lo, hi = pi
    a, b = d*lo/2, d*hi/2
    c = trig(hi*(d-1)/2, True)[0]
    e = trig(lo*(d-1)/2, True)[1]
    ratio = d/(1+d)
    assert 0 < c <= e and a > 0
    if kind == "continuous":
        lower = c-b*ratio
        upper = e-a*ratio
    else:
        x, y = d*lo/j, d*hi/j
        sl, sh = trig(x, False)[0], trig(y, False)[1]
        assert 0 < sl <= sh
        if kind == "sufficient":
            vl = trig((1+d)*lo/j, False)[0]
            vh = trig((1+d)*hi/j, False)[1]
            assert 0 < vl <= vh
            lower = c*vl-b*(y*y*vh/3+sh)
            upper = e*vh-a*(x*x*vl/3+sl)
        else:
            assert kind == "necessary"
            cl, ch = trig(y, True)[0], trig(x, True)[1]
            assert 0 < cl <= ch
            lower = c*x*cl-b*ratio*sh
            upper = e*y*ch-a*ratio*sl
    assert lower <= upper
    return int(lower > 0)-int(upper < 0)


def limits(row, previous, pi, test):
    m, j, dl, dh, al, ah, bl, bh = row
    assert j == 4*m*m
    unit = ROOT_UNIT
    test(m, "strict order", unit < al < ah < bl < bh < dl < dh < 6*unit//5)
    for kind, left, right in (("continuous", dl, dh), ("sufficient", al, ah),
                              ("necessary", bl, bh)):
        test(m, kind+" width", right == left+1)
        test(m, kind+" signs", sign(left, pi, j, kind) == 1 and
             sign(right, pi, j, kind) == -1)
    test(m, "continuous range", 110*unit < 100*dl and 100*dh < 118*unit, True)
    test(m, "necessary distance", unit < j*j*(dl-bh) and j*j*(dh-bl) < 4*unit, True)
    test(m, "sufficient distance", 6*unit < j*j*(dl-ah) and j*j*(dh-al) < 12*unit, True)
    if previous:
        test(m, "same crossing", (dl, dh) == previous[2:4])
        test(m, "sufficient increase", al > previous[5], True)
        test(m, "necessary increase", bl > previous[7], True)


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

    for row in load("costs.csv", "M N J C selected repeats bank_products convolution_products "
                    "position_bits reference_bits pass_bits prime_floor explicit_floor repeated_floor"):
        costs(row, test)
        if details:
            print(*row)
    pi = pi_interval()
    previous = None
    for row in load("limits.csv", "M J d_lo d_hi a_lo a_hi b_lo b_hi"):
        limits(row, previous, pi, test)
        previous = row
        if details:
            print(*row)
    print("411 checked 229 distorted scans, four cost rows and twelve root brackets.")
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
