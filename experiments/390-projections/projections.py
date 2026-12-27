"""390. Compare full and projected periodic unit averages for every sign sequence."""
import csv
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
EXTERNAL = (7, 11, 13, 17, 19)
ODD = (3, 5, *EXTERNAL)
Q = 60*prod(EXTERNAL)
PHI = 2*prod(p-1 for p in ODD)


def positions(menu, d):
    cycle = EXTERNAL*2
    for i in range(d):
        p, q = cycle[i:i+2]
        yield (Q//p, Q//(4*p), Q//(p*q), 2**i)[menu-1]


def terms(menu, d):
    """Integers scaled by 4^d, with the sign product applied later."""
    x = tuple(positions(menu, d))
    for row in product((-1, 0, 1), repeat=d):
        index = sum(h*y for h, y in zip(row, x)) % Q
        mask = sum(1 << i for i, h in enumerate(row) if h)
        yield index, mask, 2**row.count(0), -sum(row[::2]) % 4


def mobius_weight(r):
    return F(1, prod(1-p for p in EXTERNAL if not r % p))


def absorb(indices):
    b = 60
    steps = 0
    # A projection is the index on the still external coordinates.
    initial = len({h % (Q//b) for h in indices})
    while True:
        outside = Q//b
        projections = {h % outside for h in indices}
        primes = [p for p in EXTERNAL if any(h % p for h in projections) and not outside % p]
        choices = []
        for bits in range(1, 1 << len(primes)):
            group = prod(p for i, p in enumerate(primes) if bits >> i & 1)
            count = sum(h % (outside//group) == 0 for h in projections)
            if count*count >= group:
                choices.append((bits.bit_count(), group))
        if not choices:
            return initial, steps, b, projections
        b *= min(choices)[1]
        steps += 1


def weights(menu, d, indices):
    initial, steps, b, projections = absorb(indices)
    outside = Q//b
    denominators = {h: outside//gcd(h, outside) for h in projections}
    bound = sum(abs(mobius_weight(r)) for r in denominators.values() if r > 1)
    count, maximum = 0, 1
    for h, u in denominators.items():
        for k, v in denominators.items():
            target = lcm(u, v)
            cap = 1+sum(target % p == 0 for p in EXTERNAL)
            j = 1
            while outside//gcd(h+j*k, outside) != target:
                j += 1
                assert j <= cap
            count += j > 1
            maximum = max(maximum, j)
    return ((menu, d, len(indices), initial, steps, b, len(projections),
             bound, count, maximum), projections)


def mean(index, b, tilt):
    """Return real and imaginary parts of the mean multiplied by phi(Q)."""
    if index % (Q//b):
        return 0, 0
    scale = PHI
    for p in ODD:
        if b % p == 0 and index % p:
            scale //= 1-p
    phase = index*pow(Q//4, -1, 4) % 4
    if phase % 2:
        scale *= -tilt
    return ((scale, 0), (0, scale), (-scale, 0), (0, -scale))[phase]


def laws(d, terms_list, b, projections, tilt):
    outside = Q//b
    size = 1 << d
    den = PHI*4**d
    coefficients = {}
    for h in {term[0] for term in terms_list}:
        full = mean(h, Q, tilt)
        restricted = mean(h, b, tilt)
        # Remove exactly the external component. All other projections
        # leave at least one nonzero unrestricted character.
        assert h % outside in projections
        shift = b*((h*pow(b, -1, outside)) % outside) if outside > 1 else 0
        r = outside//gcd(h, outside)
        weight = mobius_weight(r)
        assert tuple(weight*v for v in mean(h-shift, b, tilt)) == full
        coefficients[h] = (*full, *restricted)

    answers = []
    for negative in range(size):
        a = c = a_im = c_im = 0
        for h, mask, value, phase in terms_list:
            if (mask & negative).bit_count() % 2:
                value = -value
            x, y, z, w = coefficients[h]
            if phase & 1:
                x, y, z, w = -y, x, -w, z
            if phase & 2:
                value = -value
            a += x*value
            c += z*value
            a_im += y*value
            c_im += w*value
        assert a_im == c_im == 0 and 0 <= a <= den and 0 <= c <= den
        answers.append((F(a, den), F(c, den)))
    assert all(sum(column) == 1 for column in zip(*answers))
    return answers


def signals(menu, d, tilt, answers, bound):
    errors = [abs(a-c) for a, c in answers]
    assert all(gap <= bound*c for gap, (_, c) in zip(errors, answers))
    ratio = max(abs(a-c)/c for a, c in answers if c)
    return (menu, d, tilt, sum(gap > 0 for gap in errors), max(errors),
            ratio, sum(errors)/2, 2**(d-1)*bound, F(bound, 2))


def save(name, columns, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    comparisons, tables = [], []
    for menu in range(1, 5):
        previous = {}
        for d in range(1, 7):
            expansion = list(terms(menu, d))
            row, projections = weights(menu, d, {item[0] for item in expansion})
            comparisons.append(row)
            b, bound = row[5], row[7]
            if d == 6 and menu == 1:
                first = b, projections
            if d == 6 and menu == 2:
                assert first == (b, {4*h % (Q//b) for h in projections})
            for tilt in (0, 1):
                answers = laws(d, expansion, b, projections, tilt)
                tables.append(signals(menu, d, tilt, answers, bound))
                full = [a for a, c in answers]
                half = len(full)//2
                if tilt in previous:
                    assert previous[tilt] == [x+y for x, y in zip(full[:half], full[half:])]
                previous[tilt] = full
    save("weights.csv", "menu d full initial steps B final R cancellations multiplier",
         comparisons, 24)
    save("signals.csv", "menu d tilt changed absolute relative tv coarse weighted", tables, 48)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
