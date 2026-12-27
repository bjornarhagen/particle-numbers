"""328. Check the packing with rotated bin sets and a digit-by-digit inverse."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


BASE = Path(__file__).resolve().parent


def read(name, columns):
    with (BASE / name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == columns.split()
        rows = list(table)
    assert len({row[0] for row in rows}) == len(rows)
    return {int(row[0]): row for row in rows}


def step(b):
    if b == 1:
        return 2
    return (1 << (b+1)) + 1 + b % 2


def target(b):
    return 2 if b == 1 else 5*2**b//6


def grid(b):
    period = 4**b
    m = 2**b
    # For 4u+3 the signed low digit is -1, raising u by one.
    table = bytearray([1])
    for _ in range(b):
        child = table
        table = bytearray(4*len(child))
        table[::4] = table[1::4] = child
        table[3::4] = child[1:]+child[:1]
    gaps = []
    for a in range(period):
        for d in range(1, m+1):
            if table[d*a % period]:
                gaps.append(d)
                break
        else:
            raise AssertionError((b, a, "coverage bound"))
    best = max(gaps)
    odd = max(gaps[1::2])
    first_odd = next(a for a in range(1, period, 2) if gaps[a] == odd)
    outside = first = other = ""
    if b > 1:
        offset = 1+b % 2
        family = {a for s in (-offset, offset) for a in range(s % m, period, m)}
        exact = {(s*step(b)+j*(period//offset)) % period
                 for s in (-1, 1) for j in range(offset)}
        assert max(gaps[a] for a in family) == target(b)
        assert {a for a in family if gaps[a] == target(b)} == exact
        others = [a for a, gap in enumerate(gaps) if gap >= target(b) and a not in family]
        outside = len(others)
        if outside:
            first = others[0]
        if b % 2:
            other = gaps[m+1]
    return (step(b), gaps[step(b)], other, best, gaps.index(best), gaps.count(best),
            odd, first_odd, outside, first)


def offsets(b):
    return [int(format(i, "b"), 4) for i in range(2**b)]


def sets(b):
    period = 4**b
    base = sum(1 << i for i in offsets(b))
    full = (1 << period)-1
    bins = [((base << i) & full) | (base >> (period-i)) for i in range(period)]
    wide = [p | q for p, q in zip(bins, bins[1:]+bins[:1])]
    return bins, wide


def verify(b, n, x, phi=0, every=False):
    """Test the saved position by enumerating all possible bins directly."""
    p = 4**b
    prefix = offsets(b)
    seen = set()
    for i in range(1, n+1):
        ideal = i*p*x + phi
        k = int(ideal)
        tail = 3*(ideal-k)
        support = {(k+r) % p for r in prefix}
        if tail > 2 or (every and tail == 2):
            support.update((k+r+1) % p for r in prefix)
        assert support.isdisjoint(seen)
        seen.update(support)


def intervals(points, n, every, bins):
    """For each endpoint rank give its shifted set type and next change."""
    end = len(points)
    after = None
    rows = []
    for i in reversed(range(end)):
        v = points[i]
        k, residue = divmod(n*v.numerator, v.denominator)
        carry = 3*residue >= 2*v.denominator if every else 3*residue > 2*v.denominator
        if (k, carry) != after:
            end = i+1
            after = k, carry
        rows.append((k, bins[carry], end))
    return rows[::-1]


def fixed_origin(b, bins, every):
    p = 4**b
    counts = range(1, 2**b+1)
    cuts = {Q(j, n) for n in counts for j in range(n)}
    cuts.update((Q(j)+Q(2, 3))/n for n in counts for j in range(n))
    points = sorted(cuts)
    runs = [intervals(points, n, every, bins) for n in counts]
    best = 0
    for a in range(p):
        groups = [(0, len(points), 0)]
        for n, changes in enumerate(runs, 1):
            following = []
            for i, stop, occupied in groups:
                while i < stop:
                    shift, lookup, end = changes[i]
                    end = min(end, stop)
                    bits = lookup[(n*a+shift) % p]
                    if not bits & occupied:
                        following.append((i, end, occupied | bits))
                    i = end
            if not following:
                break
            groups = following
            # Integer parts and the surviving fractional runs are sorted.
            if n > best:
                best = n
                x = (a+points[groups[0][0]])/p
    verify(b, best, x, every=every)
    return best, x


def free_origin(b, bins):
    p = 4**b
    count = target(b)+1
    slopes = {Q(j, 3*d) for d in range(1, count) for j in range(3*d)}
    tested = successes = 0
    first = None
    for v in slopes:
        q = 3*v.denominator
        dv = 3*v.numerator
        # Count distinct boundary lines through the same fractional intercept.
        occur = [0]*q
        for n in range(1, count+1):
            occur[(-n*dv) % q] += 1
            occur[(2*q//3-n*dv) % q] += 1
        for origin, lines in enumerate(occur):
            if lines < 2:
                continue
            tested += 1
            shifts = []
            for n in range(1, count+1):
                h, u = divmod(n*dv+origin, q)
                shifts.append((h, bins[3*u > 2*q]))
            for a in range(p):
                occupied = 0
                x = 0
                for h, lookup in shifts:
                    x += a
                    current = lookup[(x+h) % p]
                    if occupied & current:
                        break
                    occupied |= current
                else:
                    successes += 1
                    hit = (a+v)/p, Q(origin, q)
                    verify(b, count, *hit)
                    if first is None or hit < first:
                        first = hit
    return (tested, successes, *(first or ("", "")))


def capacity(b):
    row = grid(b)
    positions = phase = ("",)*4
    if b <= 6:
        bins = sets(b)
        positions = fixed_origin(b, bins, False) + fixed_origin(b, bins, True)
        if 2 <= b <= 5:
            phase = free_origin(b, bins)
    return (b, *row, *positions, *phase)


def recover(b, y):
    if b == 1:
        return [(1 if y >= 2 else 2, y % 2)]
    parity = unit = 0
    d = b
    if b % 2:
        parity, unit = divmod(y % 4, 2)
        y = ((y-step(b)*parity-unit)//4) % (4**(b-1))
        d -= 1
    m = 2**d
    high, low = divmod(y, m)
    answers = []
    for total in (low, low+m):
        # Recover U-2V digit by digit. A negative low digit borrows
        # from the remaining places, so add the borrow back each time.
        residue = (high-2*total-total//m) % m
        u = v = 0
        for j in range(0, d, 2):
            digit = residue % 4
            u += (digit % 2) << j
            v += (digit//2) << j
            residue = residue//4 + digit//2
        count, r = total-v, m*u+v
        if d != b:
            count, r = 2*count+parity, 4*r+unit
        if 1 <= count <= target(b):
            answers.append((count, r))
    return answers


def forward(b):
    p = 4**b
    prefixes = offsets(b)
    source = [0]*p
    for n in range(1, target(b)+1):
        start = n*step(b)
        for r in prefixes:
            y = (start+r) % p
            assert not source[y], (b, n, r, y)
            source[y] = p*n+r
    for y, code in enumerate(source):
        yield y, [divmod(code, p)] if code else []


def examples(b):
    n = target(b)
    counts = {1, 2, 3, n//2, n-n//2, n-2, n-1, n}
    complete = sum(4**j for j in range(b))
    choices = {0, 1, 4, 4**(b//2), 4**(b-1), sum(4**j for j in range(1, b, 2))}
    choices |= {complete-r for r in choices}
    for count in counts:
        for r in choices:
            yield (count*step(b)+r) % (4**b), [(count, r)]


def collision(b):
    if b == 1:
        lo = hi = 0
    else:
        digits = list(range(b % 2, b))
        split = len(digits)//2-1
        lo = sum(4**j for j in digits[:split])
        hi = sum(4**j for j in digits[split:])
    p = 4**b
    return int((step(b)+lo) % p == ((target(b)+1)*step(b)+hi) % p)


def decode(b):
    data = forward(b) if b <= 10 else examples(b)
    total = correct = missing = uncertain = wrong = 0
    for y, expected in data:
        inferred = recover(b, y)
        total += 1
        correct += len(inferred) == 1
        missing += not inferred
        uncertain += len(inferred) > 1
        wrong += inferred != expected
    return (b, "all" if b <= 10 else "stress", total, correct, missing,
            uncertain, wrong, collision(b))


def check(details):
    limits = read("capacity.csv",
                  "b step gap competitor_gap grid first ties odd_grid first_odd outsiders "
                  "first_outside probability probability_x every every_x vertices phase_hits "
                  "phase_x phase_offset")
    inverse = read("decoder.csv", "b scope reports unique unused ambiguous wrong collision")
    hits = total = examples_checked = 0
    misses, disputed = [], []

    def score(name, saved, row, tests):
        nonlocal hits
        expected = list(map(str, row))
        if details:
            print(name, *expected)
        if saved != expected:
            print("Disagreement", name, "saved", *saved, "replay", *expected)
        for label, ok in tests:
            if saved != expected:
                disputed.append((row[0], label))
            elif not ok:
                misses.append((row[0], label))
            else:
                hits += 1

    for b in range(1, 11):
        row = capacity(b)
        n = target(b)
        total += 4**b
        tests = [("explicit gap", row[2] == n), ("grid maximum", row[4] == n)]
        if b >= 2:
            tests.append(("outsiders", row[9] == 0))
            if b % 2:
                smaller = 2*2**b//3
                tests += [("competitor gap", row[3] == smaller),
                          ("odd maximum", row[7] == smaller)]
        if b <= 6:
            assert row[4] <= row[13] <= row[11] <= 2**b
            tests += [("probability one", row[11] == n), ("every", row[13] == n)]
        if 2 <= b <= 5:
            tests.append(("free origin", row[16] == 0))
        score("capacity", limits.pop(b), row, tests)
    assert not limits

    for b in (*range(1, 13), 64, 65, 256, 257, 4096, 4097):
        row = decode(b)
        examples_checked += row[2]
        unique = target(b)*2**b if b <= 10 else row[2]
        tests = [("inverse", row[3:7] == (unique, row[2]-unique, 0, 0)),
                 ("collision", row[7] == 1)]
        score("decoder", inverse.pop(b), row, tests)
    assert not inverse
    print("328 checked", total, "grid positions and", examples_checked, "decoder reports.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(disputed), disputed)
    if disputed:
        raise SystemExit("Resolve differences before interpreting these tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
