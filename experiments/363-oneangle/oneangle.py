"""363. Exact one-angle ties, nearby false hits and weighted triples."""
import csv
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
SEEDS = {1: (5, 2, 1), 2: (3, 1, 3), 3: (4, 1, 1), 4: (5, 1, 1), 8: (33, 4, 3)}
LIMITS = (64, 256, 1024, 4096, 16384, 65536)
GAPS = ((1, 2), (2, 5), (1, 8))
OUTPUT = 10**12


class Unresolved(Exception):
    """Bounds must separate before any rounding or decision."""


def rounded(low, high):
    if low*OUTPUT//1 != high*OUTPUT//1:
        raise Unresolved("trillionths")
    return low*OUTPUT//1


def sequence(a, b, size):
    terms = [0, 1]
    while len(terms) < size:
        terms.append(a*terms[-1]+b*terms[-2])
    return terms


def seed(h):
    D = h*h+4
    H = h*h+2
    k, n, g = SEEDS[h]
    for diff in range(1, g):
        for norm in (4-diff, 4+diff):
            mod = 8 if D == 8 else (17 if norm == 5 else 4)
            assert D % mod == 0 and all((i*i-norm) % mod for i in range(mod))
    a, b = (H*H-1)*H-2*H, (H*H-1)*h
    assert a % 2 == b % 2 == 0
    u, v = a//2, b//2
    assert min(u, v) > 0 and u*u-D*v*v == 1
    expected = k*k-D*n*n
    assert abs(expected-4) == g
    for _ in range(4):
        square = D*n*n+4
        assert k*k-D*n*n == expected
        assert (2*k-1)**2 < 4*square < (2*k+1)**2
        assert isqrt(square)**2 != square
        k, n = u*k+D*v*n, v*k+u*n


def ranges(h, terms, scale):
    D = h*h+4
    intended = set(terms[2::2])
    assert terms[-1] > LIMITS[-1]
    hits = shifted = extra = 0
    best = None
    for n in range(1, LIMITS[-1]+1):
        square = D*n*n+4
        k = isqrt(square)
        tie = k*k == square
        second = tie and (n-7*k) % 7 == 0
        assert tie == (n in intended)
        assert second == (n in intended and n % 7 == 0)
        hits += tie
        shifted += second
        if not tie:
            k += int(square-k*k > k)
            gap = abs(square-k*k)
            assert gap >= SEEDS[h][2]
            extra += (256*k-1)**2 < 256**2*square < (256*k+1)**2
            # Only enclose a root when it could improve the minimum.
            if best is None or gap*scale <= (2*k+1)*best[1]:
                root = isqrt(square*scale**2)
                low = root-k*scale if square > k*k else k*scale-root-1
                if best is None or low+1 < best[0]:
                    best = low, low+1, n, k, gap
                elif low <= best[1]:
                    raise Unresolved(("minimum", h, n))
        if n in LIMITS:
            low, high, winner, nearest, delta = best
            lower = F(SEEDS[h][2], 2*F(isqrt(square*scale**2), scale)+F(1, 2))
            if F(low, scale) <= lower:
                raise Unresolved(("lower bound", h, n))
            score = rounded(F(n*low, scale), F(n*high, scale))
            yield h, n, hits, shifted, extra, winner, nearest, delta, score


def weighted(weights, intervals):
    lo = hi = 0
    for w, (a, b) in zip(weights, intervals, strict=True):
        lo += w*(a if w > 0 else b)
        hi += w*(b if w > 0 else a)
    return lo, hi


def powers(h, scale, size):
    """Dyadic bounds for λ^(-i) using λ^(-1)=(h²+2−h√D)/2."""
    root = isqrt((h*h+4)*scale**2)
    x = (h*h+2)*scale-h*root
    lo, hi = (x-h)//2, (x+1)//2
    assert 0 < lo < hi < scale
    table = [(scale, scale)]
    for _ in range(size):
        a, b = table[-1]
        table.append((a*lo//scale, (b*hi+scale-1)//scale))
    return table


def triple(h, parity, kappa, j, s, t, terms, U, inv, scale):
    D = h*h+4
    indices = (j, j+s, j+t)
    weights = (U[t-s], -U[t], U[s])
    values = [terms[2*i+parity] for i in indices]
    assert sum(w*n for w, n in zip(weights, values, strict=True)) == 0
    den_lo, den_hi = weighted(weights, [inv[3*i] for i in indices])
    if den_lo <= 0:
        raise Unresolved("positive denominator")
    squares = [D*n*n+kappa for n in values]
    sign = 1 if parity == 0 and kappa < 4 else -1
    if parity == 0 and kappa == 4:
        roots = [isqrt(z) for z in squares]
        assert [r*r for r in roots] == squares
        assert sum(w*r for w, r in zip(weights, roots, strict=True)) == 0
        return 0, 0, 1
    radicals = []
    for z in squares:
        lower = isqrt(z*scale**2//D)
        radicals.append((lower, lower+int(D*lower**2 != z*scale**2)))
    lo, hi = weighted(weights, radicals)
    if sign < 0:
        lo, hi = -hi, -lo
    if lo <= 0:
        raise Unresolved("curvature sign")
    low, high = F(lo, den_hi), F(hi, den_lo)
    scaled = rounded(low, high) if sign > 0 else rounded(-high, -low)

    # |C| = κ |κ ± 4| / (8 √D r^(3δ)).
    root = isqrt(D*scale**2)
    def limit(v):
        return F(kappa*abs(kappa+8*parity-4), 8)/(v*((h+v)/2)**(3*parity))
    small, large = limit(F(root+1, scale)), limit(F(root, scale))
    if 100*low > 99*large and 100*high < 101*small:
        close = 1
    elif 100*high < 99*small or 100*low > 101*large:
        close = 0
    else:
        raise Unresolved("curvature approximation")
    return sign, scaled, close


def evaluate(scale):
    first, second, misses = [], [], []
    for h in SEEDS:
        seed(h)
        terms = sequence(h, 1, 50)
        U = sequence(h*h+2, -1, 9)
        inv = powers(h, scale, 72)
        for row in ranges(h, terms, scale):
            first.append(row)
            M, extra, gap = row[1], row[4], row[7]
            if gap != SEEDS[h][2]:
                misses.append(("winning gap", h, M))
            if M >= 4096 and 4*abs(128*extra-M) >= M:
                misses.append(("extra acceptances", h, M))
        for parity, kappa, j, (s, t) in product((0, 1), (1, 4, 9), (1, 2, 4, 8, 16), GAPS):
            key = h, parity, kappa, j, s, t
            sign, scaled, close = triple(*key, terms, U, inv, scale)
            second.append((*key, sign, scaled, close))
            if (j >= 4 and not close) or (j == h == 1 and sign and close):
                misses.append(("curvature", *key))
    assert len(first) == 30 and len(second) == 450
    return first, second, misses


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for bits in (1024, 2048, 4096):
        try:
            first, second, misses = evaluate(1 << bits)
            break
        except Unresolved as problem:
            print("unresolved at", bits, "bits", problem)
    else:
        raise SystemExit("Unresolved bounds. Tables unchanged.")
    for name, fields, rows in (
        ("ranges.csv", "h M ties shifted extra n k gap scaled", first),
        ("triples.csv", "h parity kappa j s t sign scaled close", second),
    ):
        with (HERE / name).open("w", encoding="ascii", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(rows)
    print("363 wrote 30 ranges and 450 triples at", bits, "bits")
    print(len(misses), "missed forecasts")
    for item in misses:
        print("miss", *item)


if __name__ == "__main__":
    main()
