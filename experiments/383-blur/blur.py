"""383. Bound blurred grid responses using dyadic powers and an exact primitive."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**12
HALF = F(1, 2)


def rounded(low, high):
    assert 0 <= low <= high
    result = floor(low*UNIT), ceil(high*UNIT)
    if result == (floor(high*UNIT), ceil(low*UNIT)):
        return result
    return None


def sqrt_bounds(value, scale):
    n, d = value.numerator*scale**2, value.denominator
    lo = isqrt(n//d)
    return lo, lo+int(lo*lo*d != n)


def atanh(x2, scale):
    # Bound the power series on the two rounded endpoints of sqrt(x2).
    lo, hi = sqrt_bounds(x2, scale)
    assert 0 <= lo <= hi < scale
    length = 3*scale.bit_length()
    low = high = 0
    a, b = lo, hi
    s2 = scale**2
    for j in range(1, 2*length, 2):
        low += a//j
        high += (b+j-1)//j
        a = a*lo*lo//s2
        b = (b*hi*hi+s2-1)//s2
    denominator = (2*length+1)*(s2-hi**2)
    high += (b*s2+denominator-1)//denominator
    return low, high


def rate(h):
    return HALF if h <= HALF else 1-F(1, 4)/h


def integral(a, cap, d):
    level = min(a-d, cap) if cap is not None else a-d
    if not d or level <= HALF or (cap is not None and cap <= a-4*d):
        return rounded(rate(level), rate(level))
    u2 = max(1, (a-cap)/d) if cap is not None else 1
    v2 = min(4, (a-HALF)/d)
    assert 1 <= u2 < v2 <= 4
    before = rate(cap) if cap is not None else HALF
    bits = 160
    while True:
        scale = 1 << bits
        u, U = sqrt_bounds(u2, scale)
        v, V = sqrt_bounds(v2, scale)
        r, R = sqrt_bounds(a*d, scale)
        left, left_high = atanh(d*u2/a, scale)
        right, right_high = atanh(d*v2/a, scale)
        least = F(right-left_high, R)
        most = F(right_high-left, r)
        # before*(u-1) + v-u + (2-v)/2 minus the integral correction.
        low = (1-before)*(1-F(U, scale))+F(v, 2*scale)-most/4
        high = (1-before)*(1-F(u, scale))+F(V, 2*scale)-least/4
        result = rounded(low, high)
        if result:
            return result
        bits *= 2


def limits():
    budgets = ((1, 0, None, None), (0, 1, None, None),
               (1, 0, F(3, 4), None), (HALF, HALF, None, 1),
               (2, 0, None, None), (1, 1, None, 2))
    for menu, (alpha, gamma, grids, sites) in enumerate(budgets, 1):
        terms = [] if grids is None else [grids+gamma]
        if sites is not None:
            terms.extend((sites, F(sites+gamma)/2))
        cap = min(terms, default=None)
        a = alpha+gamma
        for d in (F(0), F(1, 16), F(1, 8), F(1, 4), HALF, F(1), F(2)):
            yield (menu, d, a, -1 if cap is None else cap, *integral(a, cap, d))


def classroom(start):
    end = 2*start
    z = isqrt(10*(start.bit_length()-1))
    prime, keep = bytearray([1])*end, bytearray([1])*end
    for p in range(2, isqrt(end-1)+1):
        if prime[p]:
            for j in range(p*p, end, p):
                prime[j] = 0
            if p <= z:
                for j in range(p, end, p):
                    keep[j] = 0
    grids = [p for p in range(z+1, start) if prime[p]][:8]
    weights = [1 << (grids[-1].bit_length()-p.bit_length()) for p in grids]
    marks = bytearray(end)
    for i, q in enumerate(grids):
        for j in range(q, end, q):
            marks[j] |= 1 << i
    hits = []
    p = c = 0
    for n in range(start, end):
        if not keep[n]:
            continue
        if prime[n]:
            p += 1
            assert not marks[n]
        else:
            c += 1
            if marks[n]:
                first = (marks[n] & 15).bit_count()
                last = (marks[n] >> 4).bit_count()
                weighted = sum(x for i, x in enumerate(weights) if marks[n] >> i & 1)
                hits.append((n, first, last, weighted))
    first_cost = 1+sum(q-1 for q in grids[:4])
    all_cost = 1+sum(q-1 for q in grids)
    costs = (first_cost, all_cost, 2*all_cost, all_cost+1, all_cost)
    return (start, z, p, c), sum(weights), costs, hits


def half_powers(digits, scale):
    # Entry i represents 2^(-2^i / 2^digits) times scale.
    lo = hi = scale//2
    table = []
    for _ in range(digits):
        lo = isqrt(lo*scale)
        hi = isqrt(hi*scale-1)+1
        table.append((lo, hi))
    return list(reversed(table))


def attenuation(numerator, digits, table, scale):
    whole, remaining = divmod(numerator, 1 << digits)
    lo = hi = scale >> whole
    while remaining:
        bit = remaining & -remaining
        a, b = table[bit.bit_length()-1]
        lo = lo*a//scale
        hi = (hi*b+scale-1)//scale
        remaining -= bit
    return lo, hi


def scores(start, c, hits, total, b8, bits):
    scale = 1 << bits
    digits = 3+2*(start.bit_length()-1)
    table = half_powers(digits, scale)
    # A common denominator for all four miss factors at a single count.
    den = 2*total*scale
    losses = [[(c-len(hits))*den*den]*5 for _ in range(2)]
    for n, first, last, weighted in hits:
        bounds = attenuation(b8*n*n, digits, table, scale)
        for row, value in zip(losses, bounds):
            f = max(0, den-2*total*first*value)
            g = max(0, den-2*total*last*value)
            h = max(0, den-total*(first+last)*value)
            w = max(0, den-8*weighted*value)
            row[0] += f*den
            row[1] += h*den
            row[2] += h*h
            row[3] += f*g
            row[4] += w*den
    divisor = 2*c*den**2
    return [rounded(1-F(hi, divisor), 1-F(lo, divisor)) for hi, lo in zip(*losses)]


def readings():
    for start in (128, 256, 1024, 8192, 65536):
        counts, total, costs, hits = classroom(start)
        for b8 in (0, 1, 2, 4, 8, 16):
            bits = 160
            while True:
                result = scores(start, counts[-1], hits, total, b8, bits)
                if all(result):
                    break
                bits *= 2
            row = [*counts, F(b8, 8)]
            for cost, bounds in zip(costs, result):
                row.extend((cost, *bounds))
            yield row


def save(name, header, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("limits.csv", "menu D A M lower upper", list(limits()), 42)
    save("readings.csv", "N z primes composites b first_sites first_lo first_hi "
         "all_sites all_lo all_hi repeat_sites repeat_lo repeat_hi "
         "split_sites split_lo split_hi dyadic_sites dyadic_lo dyadic_hi",
         list(readings()), 30)
