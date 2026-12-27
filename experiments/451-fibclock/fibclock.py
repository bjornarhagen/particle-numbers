"""451. Read the two directed returns and compare the folded angles."""
import csv
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 1 << 168
# All internal values below are in UNIT ticks per turn. A square root
# has error <1 tick. The meeting formula costs <2 ticks in s, then <10^5
# in sL since L<46,369. The extra shifts, folds and max in the margins
# stay within 10^6. Dividing by 2L for time adds <2 ticks to this bound
# since L>1 and A<1. Widen to the following bound for every comparison.
PAD = 1 << 24
MISSES = []


def down(value):
    lo = (value-PAD)*10**15 // UNIT
    hi = (value+PAD)*10**15 // UNIT
    assert lo == hi, ("open rounding", lo, hi)
    return lo


def fold(value):
    pos = value % UNIT
    return min(pos, UNIT-pos)


def update(best, test, n):
    if best is None:
        return test, n
    assert abs(best[0]-test) > 2*PAD, ("open minimum", n, best[1])
    return (test, n) if test < best[0] else best


def reachable(x, v, error):
    left = max(0, x-error, 2*(v-error))
    right = min(UNIT//2, x+error, 2*(v+error))
    return left <= right


def controls(k, n, theta, s, length, v):
    trials = (
        (theta, v),
        (length//2, v),
        (length*(618 if k == 4 else 382)//1000, v),
        (theta-s, v),
        (theta+length, v),
        (2*theta, v),
        (theta+UNIT//4, v+UNIT//4),
    )
    for mode, (first, last) in enumerate(trials):
        gap = 2*fold(last)-fold(first)
        if (k, mode, n) == (8, 3, 2):
            # (3−√5)(√5−1)/2 = 2√5−4 = 2v in (0, 1/2).
            assert abs(gap) < PAD and 4*v < UNIT-PAD
            yield False
        else:
            assert abs(gap) > PAD, ("open control", k, mode, n)
            yield gap > 0


def run_clock(k, fib):
    target = set(fib)
    cuts = {fib[j]: j for j in range(10, 25)}
    s = 2*UNIT**2 // (isqrt(5*UNIT**2)+(k//2-1)*UNIT)
    hits = light = 0
    best_a = best_t = lamp_a = lamp_t = None
    tests = []
    calls = [bytearray([0]) for _ in range(7)]
    for n in range(1, fib[-1]+1):
        length = isqrt((n*n+1)*UNIT**2)
        theta = s*length//UNIT
        x, v = fold(theta), length-n*UNIT
        for answers, answer in zip(calls, controls(k, n, theta, s, length, v), strict=True):
            answers.append(answer)
        yes = bool(calls[0][n])
        lamp_gap = fold(2*v)-x
        assert abs(lamp_gap) > PAD, ("open lamp", k, n)
        lit = lamp_gap > 0
        hits += yes
        light += lit
        if yes != (n in target) or lit != (n in target and (k == 4 or n > 1)):
            MISSES.append(("individual", k, n, yes, lit))
        angle = max(abs(x-2*v)//3, v-UNIT//4)
        assert angle > PAD and reachable(x, v, angle+PAD)
        assert not reachable(x, v, angle-PAD)
        wait = angle*UNIT//(2*length)
        best_a = update(best_a, angle, n)
        best_t = update(best_t, wait, n)
        if k == 4:
            lamp = abs(lamp_gap)//3
            lamp_a = update(lamp_a, lamp, n)
            lamp_t = update(lamp_t, lamp*UNIT//(2*length), n)
        if n not in cuts:
            continue
        j = cuts[n]
        if k == 4 and (lamp_a != best_a or lamp_t != best_t):
            MISSES.append(("lamp minima", k, j))
        tests.append((k, j, n, hits, light, down(x), down(v),
                      down(best_a[0]), best_a[1], down(best_t[0]), best_t[1]))
        prior = fib[j-1]
        guess = n if (j % 2 == 1) == (k == 4) else prior
        for what, got, wanted in (
            ("angle hits", hits, j-1), ("lamp hits", light, j-1-(k == 8)),
            ("angle count", best_a[1], guess), ("timing count", best_t[1], n if k == 8 else guess)
        ):
            if got != wanted:
                MISSES.append((k, j, what, got, wanted))

    changes = []
    for mode, decisions in enumerate(calls):
        missed = [n for n in range(1, len(decisions)) if n in target and not decisions[n]]
        extra = [n for n in range(1, len(decisions)) if n not in target and decisions[n]]
        changes.append((k, mode, sum(decisions), len(missed), len(extra),
                        missed[0] if missed else 0, extra[0] if extra else 0))
    forecasts = [
        not any(changes[0][3:]),
        all(calls[1][n] == (n == 1 or n % 2 == 0) for n in range(1, fib[-1]+1)),
        not calls[2][fib[20]] and calls[2][500],
        not calls[3][fib[20]] and calls[3][fib[20]+1] and (k != 8 or not calls[3][2]),
        not calls[4][fib[21 if k == 4 else 20]],
        calls[5][fib[21]//2],
        all(calls[6][1:]),
    ]
    MISSES.extend(("control", k, i) for i, hit in enumerate(forecasts) if not hit)
    return tests, changes


def save(name, header, rows):
    with (HERE/name).open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    fib = [0, 1]
    while len(fib) <= 24:
        fib.append(fib[-1]+fib[-2])
    assert fib[-1] == 46368
    tests, checks = [], []
    for speed in (4, 8):
        a, b = run_clock(speed, fib)
        tests.extend(a)
        checks.extend(b)
    assert len(tests) == 30 and len(checks) == 14
    save("tests.csv", "k j M hits light x v A nA T nT", tests)
    save("controls.csv", "k mode yes missed extra first_miss first_extra", checks)
    print("451 read", len(tests), "ranges and", len(checks), "controls")
    print("Forecast misses", len(MISSES), MISSES[:40])


if __name__ == "__main__":
    main()
