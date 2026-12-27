"""454. Compare the silver clock to the parity-shifted return clocks."""
import csv
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
LAST = 65536
S = 1 << 176
HALF = S//2
# One square-root floor costs less than one S-tick. Each clock factor
# has error <2 ticks, hence each unwrapped displacement and its fold
# cost <140000 ticks. Multipliers on the left below are at most three,
# or √1028 for the zero-offset comparison. Dividing the errors by
# 1+c, then 2L, only adds a few ticks. Cover all these by a common pad.
PAD = 1 << 26
MISSES = []


def expect(label, ok):
    if not ok:
        MISSES.append(label)


def root(square):
    return isqrt(square*S*S)


def fold(value):
    return HALF-abs(value % S-HALF)


def positive(value):
    assert abs(value) > PAD, ("open sign", value)
    return value > 0


def rounded_down(value):
    low = (value-PAD)*10**15//S
    assert low == (value+PAD)*10**15//S
    return low


def sequence(h, a=0, b=1):
    values = [a, b]
    while values[-1] <= LAST:
        values.append(h*values[-1]+values[-2])
    return values[:-1]


def unshifted(h):
    truth = set(sequence(h)[1:])
    r = root(h*h+4)
    alpha = (r-h*S)//2
    B = 4 if h == 1 else min(h, 4)
    passed, watch = set(), {}
    for n in range(1, LAST+1):
        L = root(n*n+1)
        x, v = fold(alpha*L//S), L-n*S
        if positive((B+1)*v-x*r//S):
            passed.add(n)
        if h == 2 and n in (5, 7):
            watch[n] = x, v
    missed = truth-passed
    extra = passed-truth
    if h == 2:
        x, v = watch[5]
        a, b = watch[7]
        expect("Pell reversed pair", positive((x*b-a*v)//S))
        expect("first reversed examples", min(missed, default=0) == 5 and min(extra, default=0) == 7)
    else:
        expect(("no offsets", h), passed == truth)
    return h, len(truth), len(passed), len(missed), len(extra), min(missed, default=0), min(extra, default=0)


def better(previous, cost, n):
    if previous is None:
        return cost, n
    assert abs(previous[0]-cost) > 2*PAD, ("open minimum", n, previous)
    return (cost, n) if cost < previous[0] else previous


def clocks(k):
    terms = sequence(2)
    rivals = [None, None]+sequence(2, 1, 4)
    ranks = {n: j for j, n in enumerate(terms) if j}
    ends = {terms[j]: j for j in range(6, 14)}
    ends[LAST] = 0
    # s is twice the time to one whole relative turn.
    s = 2*S*S//(2*root(2)+(k-2)*S)
    num, den, thousandths = (1, 1, 293) if k == 6 else (4, 3, 707)
    smallest_a = smallest_t = None
    totals = [0]*10
    rows = []
    for n in range(1, LAST+1):
        L = root(n*n+1)
        v = L-n*S
        raw = fold(s*L//S)
        r = isqrt((n*n+1)//2)
        aligned = n*n+1 == 2*r*r
        if k == 2 and aligned:
            # On the whole family L=r√2, sL=r. At k=6, sL=L-r.
            assert raw < PAD
            raw = 0
        x = HALF-raw
        answer = positive(num*v-den*x)
        lamp = positive(raw+v-HALF)
        if k == 6 and aligned:
            # sL=L-r, so the unshifted rule is tied and fails.
            assert abs(raw-v) < PAD
            plain = False
        else:
            plain = positive(num*v-den*raw)
        disturbed = positive(num*v-den*fold(thousandths*L//1000+HALF))
        term = n in ranks
        expect(("angle", k, n), answer == term)
        expect(("lamp", k, n), lamp == (term and (k == 6 or ranks[n] % 2 == 0)))
        if n in ((1, 3) if k == 6 else (2, 4)):
            expect(("raw", k, n), plain == (n >= 3))
        if n in (500, 985):
            expect(("rounded", k, n), disturbed == (n == 500))
        totals[0] += term
        totals[1] += answer
        for p, yes in enumerate([answer, lamp, plain, disturbed]):
            if yes != term:
                totals[2+2*p+int(yes)] += 1
        angle = max(abs(den*x-num*v)//(den+num), v-den*S//(2*num))
        assert angle > PAD
        time = angle*S//(2*L)
        smallest_a = better(smallest_a, angle, n)
        smallest_t = better(smallest_t, time, n)
        if n not in ends:
            continue
        j = ends[n]
        A, na = smallest_a
        T, nt = smallest_t
        rows.append((k, j, n, *totals[:4], rounded_down(A), na, rounded_down(T), nt, *totals[4:]))
        if j:
            ga = gt = n
            if j % 2 == 0:
                if k == 6:
                    ga = terms[j-1]
                else:
                    ga = gt = rivals[j]
            expect(("angular", k, j, na, ga), na == ga)
            expect(("timing", k, j, nt, gt), nt == gt)
    return rows


def save(name, header, rows):
    with (BASE/name).open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cases = [unshifted(h) for h in (1, 2, 3, 4, 5, 8, 13, 32)]
    controls = clocks(6)+clocks(2)
    assert len(cases) == 8 and len(controls) == 18
    save("tests.csv", "h wanted yes missed extra first_miss first_extra", cases)
    save("controls.csv", "k j M wanted yes missed extra A nA T nT lamp_miss lamp_extra "
         "raw_miss raw_extra rounded_miss rounded_extra", controls)
    print("454 ran eight lists and 18 ranges through", LAST)
    print("Forecast misses", len(MISSES), MISSES[:40])
