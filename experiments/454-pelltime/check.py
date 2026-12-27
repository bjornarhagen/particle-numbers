"""454. Independent integer norms, integer interval calls and tie projections."""
import argparse
import csv
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
MAXIMUM = 65536
ONE = 10**60
F2 = isqrt(2*ONE**2)
# Working in ONE-ticks, flooring √D costs <1 tick. For s=α the
# squared denominator in the meeting formula costs ≤64 ticks and
# exceeds 4*ONE. For the k=6 clock, 3−2√2>.17 leaves relative error
# below 12/ONE in the square. After taking roots and flooring, even
# 20*65537 ticks per displacement suffice. Radius multiplication,
# projection and timing conversion cost under 10^8 ticks in all.
GUARD = 10**11
MISSED = []


def read(name, columns):
    with (HERE/name).open(encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == columns.split()
        return [tuple(map(int, row)) for row in reader]


def expect(tag, condition):
    if not condition:
        MISSED.append(tag)


def term(h, n, root):
    # Use the gap identity. Both endpoint floors must give the same m.
    a = n*(root-h*ONE)+ONE
    m = a//(2*ONE)
    assert (a+n)//(2*ONE) == m
    return abs(m*m+h*n*m-n*n) == 1


def nearest_gap(z):
    return abs(z-ONE*((z+ONE//2)//ONE))


def measure(square):
    # v=1/(L+n) is computed separately in the caller.
    return isqrt(square*ONE*ONE)


def interval(z, radius):
    def contains(r):
        return (z-r)//ONE+1 <= (z+r-1)//ONE

    lower = contains(radius-GUARD)
    upper = contains(radius+GUARD)
    assert lower == upper, ("unresolved interval", z, radius)
    return lower


def unshifted(h):
    r = isqrt((h*h+4)*ONE**2)
    rate_squared = (2*h*h+4)*ONE+2*h*r
    multiplier = 1+(4 if h == 1 else min(4, h))
    good = calls = loss = extras = miss_at = extra_at = 0
    ratio = {}
    for n in range(1, MAXIMUM+1):
        square = n*n+1
        v = ONE**2//(measure(square)+n*ONE)
        z = isqrt(4*square*ONE**3//rate_squared)
        called = interval(z, multiplier*v*ONE//r)
        wanted = term(h, n, r)
        calls += called
        good += wanted
        if wanted and not called:
            loss += 1
            miss_at = miss_at or n
        if called and not wanted:
            extras += 1
            extra_at = extra_at or n
        if h == 2 and n in (5, 7):
            x = nearest_gap(z)
            ratio[n] = ((x-GUARD)*ONE//(v+GUARD), (x+GUARD)*ONE//(v-GUARD)+1)
    if h == 2:
        expect("ratio order", ratio[5][0] > ratio[7][1])
        expect("Pell first errors", (miss_at, extra_at) == (5, 7))
    else:
        expect(("unshifted", h), not loss and not extras)
    return h, good, calls, loss, extras, miss_at, extra_at


def show(x):
    result = (x-GUARD)//10**45
    assert result == (x+GUARD)//10**45
    return result


def lamp(z, L):
    # cos(2πz)+cos(2πL) = 2 cos(π(z+L)) cos(π(z−L)).
    p, q = z+L+ONE//2, z-L+ONE//2
    assert min(nearest_gap(p), nearest_gap(q)) > GUARD
    return (p//ONE+q//ONE) % 2 == 1


def control(speed):
    num, den = (1, 1) if speed == 6 else (4, 3)
    twice_square = 3*ONE-2*F2 if speed == 6 else ONE
    rounded = (isqrt(twice_square*ONE//2)*1000+ONE//2)//ONE
    assert rounded == (293 if speed == 6 else 707)
    pell_root = isqrt(8*ONE**2)
    terms = [i for i in range(1, MAXIMUM+1) if term(2, i, pell_root)]
    assert len(terms) == 13
    endpoints = {terms[j-1]: j for j in range(6, 14)}
    endpoints[MAXIMUM] = 0
    labels = set(terms)
    summaries = []
    counts = [[0, 0] for _ in range(4)]
    margins, waits = [], []
    hits = correct = 0
    for n in range(1, MAXIMUM+1):
        square = n*n+1
        target = n in labels
        L = measure(square)
        v = ONE**2//(L+n*ONE)
        z = isqrt(square*twice_square*ONE//2)
        x = nearest_gap(z+ONE//2)
        # Check the integer candidate obtained from L/√2 using its
        # squared equation. This covers every exact endpoint, even when
        # n is not a term of the Pell list under test.
        candidate = (L+F2//2)//F2
        aligned = 2*candidate*candidate == square
        if speed == 2 and aligned:
            assert x == ONE//2 and z == candidate*ONE
        radius = num*v//den
        full = interval(z+ONE//2, radius)
        luminous = lamp(z, L)
        if speed == 6 and aligned:
            # For L=candidate·√2 the left endpoint is n−candidate
            # exactly. With open endpoints the interval is empty of
            # integers because its length 2v is strictly below one.
            assert abs(z-radius-(n-candidate)*ONE) < GUARD
            assert GUARD < 2*radius < ONE-GUARD
            uncorrected = False
        else:
            uncorrected = interval(z, radius)
        rough = interval(rounded*L//1000+ONE//2, radius)
        hits += full
        correct += target
        for data, answer in zip(counts, [full, luminous, uncorrected, rough], strict=True):
            if answer != target:
                data[int(answer)] += 1
        expect(("full", speed, n), full == target)
        # Pell terms have the parity of their index.
        expect(("lamp", speed, n), luminous == (target and (speed == 6 or n % 2 == 0)))
        if n == (1 if speed == 6 else 2):
            expect(("raw miss", speed), not uncorrected)
        if n == (3 if speed == 6 else 4):
            expect(("raw extra", speed), uncorrected)
        if n == 500 or n == 985:
            expect(("rounded", speed, n), rough == (n == 500))

        y = min(den*ONE//(2*num), den*(x+v)//(num+den))
        bound = max(abs(x-num*y//den), abs(y-v))
        margins.append((bound, n))
        waits.append((bound*ONE//(2*L), n))
        if n not in endpoints:
            continue
        j = endpoints[n]
        (a, na), (other, _) = sorted(margins)[:2]
        (t, nt), (second, _) = sorted(waits)[:2]
        assert min(other-a, second-t) > 2*GUARD
        summaries.append((speed, j, n, correct, hits, *counts[0], show(a), na, show(t), nt,
                          *counts[1], *counts[2], *counts[3]))
        if j:
            previous = terms[j-2]
            # Consecutive linear combinations obey the same recurrence,
            # H₂=2·2−3·1, H₃=2·5−3·2.
            rival = 2*n-3*previous
            ga = n if j % 2 else (previous if speed == 6 else rival)
            gt = n if j % 2 or speed == 6 else rival
            expect(("angle", speed, j, na, ga), na == ga)
            expect(("time", speed, j, nt, gt), nt == gt)
    return summaries


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    detailed = parser.parse_args().details
    estimates = [unshifted(h) for h in [1, 2, 3, 4, 5, 8, 13, 32]]
    clocks = control(6)+control(2)
    assert estimates == read("tests.csv", "h wanted yes missed extra first_miss first_extra")
    assert clocks == read("controls.csv", "k j M wanted yes missed extra A nA T nT "
                         "lamp_miss lamp_extra raw_miss raw_extra rounded_miss rounded_extra")
    if detailed:
        for row in estimates+clocks:
            print(*row)
    print("454 verified", len(estimates), "unshifted lists and", len(clocks), "Pell ranges")
    print("Forecast misses", len(MISSED), MISSED[:40])


if __name__ == "__main__":
    main()
