"""356. Count through cuts and locate the end of each accepted square interval."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
S = 1 << 144


class Tests:
    def __init__(self):
        self.hits = 0
        self.missed = []
        self.open = []

    def record(self, key, name, agrees, passed):
        if not agrees:
            self.open.append((key, name))
        elif passed:
            self.hits += 1
        else:
            self.missed.append((key, name))


def table(name, header, length):
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        rows = list(reader)
    assert len(rows) == length
    return iter(rows)


def split(start, root, h, shift, blocks):
    assert start//blocks > shift and blocks <= 2*h
    last = gain = broken = 0
    for j in range(1, blocks+1):
        cut = start+j*start//blocks
        left = min(h, 1+isqrt(cut-1)-root)
        moved = min(h, 1+isqrt(cut-1-shift)-root)
        excess = left-moved
        assert excess in (0, 1)
        broken += excess
        gain += max(0, excess-last)
        last = excess
    assert last == 0
    return broken, Q(h+gain, 2*h), Q(h+blocks//2, 2*h)


def drift(x, n):
    """Fourth-power identity with both square roots bounded outwards."""
    s = isqrt(n*S*S//x)
    z = isqrt((x*x+n*n)*S*S//(2*x*x))
    # center +/- x bounds S*x*(1+n/x-sqrt(n/x)+sqrt((1+(n/x)^2)/2)).
    center = (x+n)*S+x*(z-s)
    lo = Q(4*x*x*(s-S)**4, (center+x)*S**3)
    hi = Q(4*x*x*(s+1-S)**4, (center-x)*S**3)
    return lo, hi


def accepts(x, n):
    lo, hi = drift(x, n)
    if hi <= 1:
        return True
    if lo > 1:
        return False
    raise ArithmeticError("Unresolved drift comparison")


def camera(start, k, h, shift, count):
    # A shift cannot pass. Its positive distance above k (or a later
    # root) exceeds 1/(8 sqrt(start)) and the total is under half a turn.
    assert count**8 >= start and 1 <= shift < 2*k+1
    assert 8*start < 64*start*shift**2 and Q(1, 64)+Q(shift, 2*k) < Q(1, 2)
    hits = 0
    for j in range(count):
        x = start+j*start//count
        lo, hi = x, start+(j+1)*start//count
        assert accepts(x, lo)
        while hi-lo > 1:
            mid = (lo+hi)//2
            if accepts(x, mid):
                lo = mid
            else:
                hi = mid
        last = min(k+h-1, isqrt(lo))
        hits += max(0, last-isqrt(x-1))
    final = drift(start, start+start//count-1)
    a, b = ((z*10**9+Q(1, 2))//1 for z in final)
    if a != b:
        raise ArithmeticError("Unresolved drift rounding")
    return (hits, 0, Q(hits+h, 2*h), a), final


def near_prediction(k, blocks, h, hits):
    # Use a = fourth root of two. C = 2 a^3 (2a-1)/(5(a²-1)).
    u = isqrt(isqrt(2*S**4))
    a, b = Q(u, S), Q(u+1, S)
    factor = Q(2*blocks, 5*isqrt(k))
    lo = factor*a**3*(2*a-1)/(b*b-1)
    hi = factor*b**3*(2*b-1)/(a*a-1)
    target = Q(10*hits, h)
    if 9*hi <= target <= 11*lo:
        return True
    if target < 9*lo or target > 11*hi:
        return False
    raise ArithmeticError("Unresolved acceptance estimate")


def verify(j, splits, scales, tests, details):
    k = 2**j
    start = k**2
    b = 1
    while factorial(b+1) <= isqrt(k):
        b += 1
    shift = factorial(b)
    h = 0
    while (k+h)**2+shift < 2*start:
        h += 1
    assert shift**2 <= k < factorial(b+1)**2 and shift < 2*k+1
    assert (k+h-1)**2+shift < 2*start <= (k+h)**2+shift
    for name, count in (("three", 3), ("log", start.bit_length()-1),
                        ("eighth", isqrt(isqrt(k))), ("quarter", isqrt(k)), ("support", 2*h)):
        key = j, name
        broken, equal, chosen = split(start, k, h, shift, count)
        row = (j, start, shift, h, name, count, broken, equal, chosen)
        ok = next(splits) == list(map(str, row))
        tests.record(key, "split fields", ok, True)
        tests.record(key, "score bounds", ok, Q(1, 2) <= equal <= chosen <= 1)
        tests.record(key, "split bound", ok, equal <= Q(h+broken, 2*h))
        if name == "log":
            tests.record(key, "no gain", ok, equal == Q(1, 2))
        if name == "support":
            tests.record(key, "chosen perfect", ok, chosen == 1)
            tests.record(key, "below 55 percent", ok, equal < Q(55, 100))
        if details:
            print("j", j, name, "blocks", count, "split", broken,
                  "equal", f"{float(equal):.6%}", "chosen", f"{float(chosen):.6%}")
        if name in ("three", "support"):
            continue
        values, drift_bounds = camera(start, k, h, shift, count)
        hits, extra, score, last = values
        row = (j, name, count, h, *values)
        ok = next(scales) == list(map(str, row))
        tests.record(key, "movie fields", ok, True)
        tests.record(key, "no shifts accepted", ok, extra == 0)
        tests.record(key, "above chance", ok, score > Q(1, 2))
        if name == "quarter":
            tests.record(key, "perfect movie", ok, score == 1)
        elif j >= 16:
            lo, hi = drift_bounds
            tests.record(key, "endpoint above threshold", ok and (lo > 1 or hi <= 1), lo > 1)
            tests.record(key, "within 10 percent", ok, near_prediction(k, count, h, hits))
        if details:
            print("  accepted", hits, "of", h, "score", f"{float(score):.6%}",
                  "drift", last, "billionths")


def check(details):
    tests = Tests()
    splits = table("split.csv", "j N M H schedule B split equal chosen", 20)
    scales = table("scales.csv", "j schedule B H accepted false_yes accuracy drift", 12)
    for j in range(8, 21, 4):
        verify(j, splits, scales, tests, details)
    assert next(splits, None) is None and next(scales, None) is None
    assert tests.hits+len(tests.missed)+len(tests.open) == 120
    print("356 checked 20 partitions and 12 movie measurements.")
    print("Hits", tests.hits)
    print("Misses", len(tests.missed), tests.missed)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
