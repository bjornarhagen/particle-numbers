"""328. Exact packing on the circle and an inverse using alternate bits."""
import csv
from fractions import Fraction as Q
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
STRESS = (11, 12, 64, 65, 256, 257, 4096, 4097)


def design(b):
    if b == 1:
        return 2, 2
    m = 1 << (b - b % 2)
    return (2*m+1) << (b % 2), (5*m//6) << (b % 2)


def differences(b):
    values = [0]
    for _ in range(b):
        values = [4*v+d for v in values for d in (-1, 0, 1)]
    allowed = bytearray(4**b)
    for v in values:
        allowed[v] = 1  # negative indices give the reductions too
    return allowed


def grid(b, allowed):
    step, n = design(b)
    period = len(allowed)
    mask = period-1
    m = 1 << (b - b % 2)
    lift = 1 << (b % 2)
    competitor = 2*m+1 if b >= 3 and b % 2 else None
    best = odd = ties = outsiders = 0
    outside_at = alternative = ""
    for a in range(period):
        pos, gap = a, 1
        while not allowed[pos]:
            pos = (pos+a) & mask
            gap += 1
        if gap > best:
            best, first, ties = gap, a, 0
        ties += gap == best
        if a % 2 and gap > odd:
            odd, odd_at = gap, a
        if a == step:
            explicit = gap
        if a == competitor:
            alternative = gap
        if b > 1:
            family = a % (lift*m) in (lift, lift*(m-1))
            if family:
                winner = a % (lift*m*m) in (step, lift*m*m-step)
                assert gap <= n and (gap == n) == winner
            elif gap >= n:
                if not outsiders:
                    outside_at = a
                outsiders += 1
    return (step, explicit, alternative, best, first, ties, odd, odd_at,
            outsiders if b > 1 else "", outside_at)


def masks(allowed, size):
    """Bit a survives iff the two shifted sets of reports do not meet."""
    period = len(allowed)
    table = np.frombuffer(allowed, dtype=np.uint8)
    steps = np.arange(period, dtype=np.int64)
    result = [None]
    for d in range(1, size):
        row = []
        for t in range(-1, d+2):
            keep = 1-table[(d*steps+t) % period]
            row.append(int.from_bytes(np.packbits(keep, bitorder="little"), "little"))
        result.append(row)
    return result


def survivors(good, v, phi, count, every=False):
    """Return the longest possible prefix and all surviving step bits."""
    size = len(good)
    live = (1 << (size*size))-1
    previous = []
    den = v.denominator*phi.denominator
    inc = v.numerator*phi.denominator
    y = phi.numerator*v.denominator
    for n in range(1, count+1):
        y += inc
        shift, u = divmod(y, den)
        carry = 3*u+every > 2*den
        remaining = live
        for d, (other, extra) in enumerate(reversed(previous), 1):
            row = good[d]
            # The index for t is t+1. Include every pair of possible shifts.
            delta = shift-other
            remaining &= row[delta+1]
            if extra:
                remaining &= row[delta]
            if carry:
                remaining &= row[delta+2]
            if not remaining:
                return n-1, live
        live = remaining
        previous.append((shift, carry))
    return count, live


def least(mask):
    return (mask & -mask).bit_length()-1


def zero_phase(good, every):
    m = len(good)
    points = {Q(3*j+u, 3*n) for n in range(1, m+1)
              for j in range(n) for u in (0, 2)}
    best, x = 0, Q(1)
    for v in points:
        size, live = survivors(good, v, Q(0), m, every)
        if size >= best:
            position = (least(live)+v)/(m*m)
            if size > best or position < x:
                best, x = size, position
    return best, x


def free_phase(good, count):
    vertices = set()
    for i in range(1, count):
        for d in range(1, count-i+1):
            for left in (Q(0), Q(2, 3)):
                for right in (Q(0), Q(2, 3)):
                    for j in range(d):
                        v = ((right-left+j)/d) % 1
                        vertices.add((v, (left-i*v) % 1))
    first = None
    total = 0
    for v, phi in vertices:
        size, live = survivors(good, v, phi, count)
        if size == count:
            total += live.bit_count()
            position = (least(live)+v)/(len(good)**2), phi
            if first is None or position < first:
                first = position
    return len(vertices), total, *(first or ("", ""))


def capacity(b):
    m = 2**b
    _, n = design(b)
    allowed = differences(b)
    row = grid(b, allowed)
    positions = phase = ("",)*4
    if b <= 6:
        good = masks(allowed, m)
        positions = zero_phase(good, False) + zero_phase(good, True)
        if 2 <= b <= 5:
            phase = free_phase(good, n+1)
    return (b, *row, *positions, *phase)


def decode(b, report):
    """List compatible (count, offset) pairs without trying the counts."""
    if b == 1:
        return [(2-(report >> 1), report & 1)]
    step, limit = design(b)
    odd = b % 2
    parity = (report >> 1) & odd
    units = report & odd
    if odd:
        report = ((report-(step if parity else 0)-units) & ((1 << (2*b))-1)) >> 2
    width = b-odd
    m = 1 << width
    mask = (m-1)//3
    hi, lo = report >> width, report & (m-1)
    pairs = []
    for carry in (0, 1):
        word = (hi-2*lo-carry+2*mask) & (m-1)
        u = word & mask
        v = mask-((word >> 1) & mask)
        n = ((lo+(carry << width)-v) << odd)+parity
        if 1 <= n <= limit:
            pairs.append((n, (((u << width)+v) << (2*odd))+units))
    return pairs


def witness(b, step, n):
    if b == 1:
        left = right = 0
    else:
        m = 1 << (b - b % 2)
        left = ((m//4-1)//3) << (2*(b % 2))
        right = (m//4 + m*((m-1)//3)) << (2*(b % 2))
    period = 4**b
    mask = (period-1)//3
    return int((left | right) & ~mask == 0 and (left-right-n*step) % period == 0)


def reports(b, step, n):
    period = 4**b
    if b <= 10:
        for y in range(period):
            yield y, None
        return
    mask = (period-1)//3
    offsets = {0, 1, mask, mask-1}
    for j in (1, b//2, b-1):
        offsets.update((4**j, mask-4**j))
    even = ((1 << (4*((b+1)//2)))-1)//15
    offsets.update((even, mask-even))
    for count in {1, 2, 3, n//2, (n+1)//2, n-2, n-1, n}:
        for error in offsets:
            yield (step*count+error) % period, (count, error)


def inverse(b):
    step, n = design(b)
    period = 4**b
    mask = (period-1)//3
    total = unique = unused = ambiguous = wrong = 0
    for y, given in reports(b, step, n):
        pairs = decode(b, y)
        total += 1
        unique += len(pairs) == 1
        unused += not pairs
        ambiguous += len(pairs) > 1
        if given is not None:
            wrong += pairs != [given]
        elif pairs:
            wrong += any((r & ~mask) or (n0*step+r) % period != y for n0, r in pairs)
    return (b, "all" if b <= 10 else "stress", total, unique, unused, ambiguous,
            wrong, witness(b, step, n))


def save(name, columns, rows):
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def run():
    depths = tuple(range(1, 11))
    save("capacity.csv",
         "b step gap competitor_gap grid first ties odd_grid first_odd outsiders "
         "first_outside probability probability_x every every_x vertices phase_hits "
         "phase_x phase_offset", (capacity(b) for b in depths))
    save("decoder.csv", "b scope reports unique unused ambiguous wrong collision",
         (inverse(b) for b in depths+STRESS))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
