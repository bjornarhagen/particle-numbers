"""370. Compute recurring records and compare them with direct searches."""
import csv
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
SETTINGS = (
    (1, 1, 5, 2, 9, 4),
    (2, 3, 3, 1, 3, 1),
    (3, 1, 4, 1, 649, 180),
    (4, 1, 5, 1, 9, 2),
    (8, 3, 33, 4, 33, 4),
)


class Refine(Exception):
    """A strict comparison or saved field still needs more bits."""


@dataclass(frozen=True)
class Pair:
    """a+b√D, using one D throughout each study of a given h."""
    a: int | F
    b: int | F = 0

    def norm(self):
        return self.a*self.a-D*self.b*self.b

    def gap(self):
        return abs(self.norm()-4)

    def scaled(self, m):
        return Pair(m*self.a, m*self.b)

    def __mul__(self, y):
        return Pair(self.a*y.a+D*self.b*y.b, self.a*y.b+self.b*y.a)

    def __truediv__(self, y):
        v = self*Pair(y.a, -y.b)
        return v.scaled(F(1, y.norm()))

    def __lt__(self, y):
        a, b = self.a-y.a, self.b-y.b
        if b == 0:
            return a < 0
        if b > 0:
            return a < 0 and a*a > D*b*b
        return a <= 0 or a*a < D*b*b

    def floor(self):
        den = lcm(self.a.denominator, self.b.denominator)
        a, b = int(self.a*den), int(self.b*den)
        t = isqrt(D*b*b)
        # D is nonsquare. A nonzero negative root rounds past -t.
        return (a+(t if b >= 0 else -t-1))//den


def small_log(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    a, b = z.numerator, z.denominator
    u, v = a, b
    low = high = 0
    count = BITS//3+3
    for j in range(count):
        den = v*(2*j+1)
        low += 2*S*u//den
        high -= (-2*S*u)//den
        u *= a*a
        v *= b*b
    high -= (-2*S*u*b*b)//(v*(2*count+1)*(b*b-a*a))
    return low, high


def log_at(x):
    assert x > 0
    shift = x.numerator.bit_length()-x.denominator.bit_length()
    if x < F(2)**shift:
        shift -= 1
    a, b = small_log(x/F(2)**shift)
    c, d = (shift*t for t in LOG2)
    return a+min(c, d), b+max(c, d)


def logarithm(x):
    root = isqrt(D*S*S)
    a, b = sorted(x.a+x.b*F(t, S) for t in (root, root+1))
    return log_at(a)[0], log_at(b)[1]


def weight(x, unit_log, wins, misses, key):
    low, high = logarithm(x)
    if low <= 0:
        raise Refine("positive weight")
    a, b = F(low, unit_log[1]), F(high, unit_log[0])
    observed = F(wins, 4033)
    left, right = observed-F(1, 100), observed+F(1, 100)
    if b < left or a > right:
        misses.append(("observed share", *key))
    elif not left < a <= b < right:
        raise Refine("observed share")
    m, n = ((val*10**9+F(1, 2))//1 for val in (a, b))
    if m != n:
        raise Refine("log weight")
    return m


def candidates(seed, unit, g):
    assert isqrt(D)**2 < D and unit.norm() == 1 and unit < Pair(1300)
    assert seed.gap() == g and seed.a > 0 and seed.b > 0
    assert (2*seed.a-1)**2 < 4*(D*seed.b**2+4) < (2*seed.a+1)**2
    q = unit.scaled(g).floor()
    assert Pair(q) < unit.scaled(g) < Pair(q+1)
    bound = Pair(8*q*(q+4)+2*seed.a, 2*seed.b)
    assert Pair(8*q) < bound and Pair(q+4) < bound*Pair(0, 1)
    assert Pair(16*q*q*(q+4)) < bound*bound
    assert Pair(2*(q+4)) < bound*bound
    assert unit*unit*unit*bound < Pair(0, 2*4**64+1)
    # U<2u. Round the half-width up before bounding |N|.
    width = (2*unit.a+q+5)//2
    height = isqrt(width**2//D)
    out = []
    for n in range(-height, height+1):
        offset = D*n*n+4
        for k in range(-width, width+1):
            if 1 <= abs(k*k-offset) <= q:
                x = Pair(k, n)
                if not x < Pair(1) and x < unit:
                    out.append(x)
    out.sort()
    assert min(x.gap() for x in out) == g
    return out


def recurring(items, unit):
    scores = [Pair(x.gap())/x for x in items]
    best = unit*min(scores)
    kept = []
    for x, score in zip(items, scores, strict=True):
        if score < best:
            best = score
            kept.append(x)
    assert kept
    return kept


def power_winners(kept, unit):
    # A cut advances through the records in their exact coordinate order.
    previous = len(kept)-1
    last = kept[-1]*Pair(unit.a, -unit.b)
    i, power, x = 0, Pair(1), kept[0]
    j = 3
    while True:
        cutoff = Pair(0, 2*4**j+1)
        while x < cutoff:
            previous, last = i, x
            i += 1
            if i == len(kept):
                i = 0
                power = power*unit
            x = kept[i]*power
        assert last < cutoff < x
        if j >= 64:
            assert last.b <= 4**j < x.b
        yield j, previous, last
        j += 1


def distance(k, radicand):
    # The root is irrational here. Floor the direct absolute distance.
    root = isqrt(radicand*S*S)
    return root-k*S if root >= k*S else k*S-root-1


def scan():
    best, winner, n = S, None, 0
    for j in range(3, 10):
        while n < 4**j:
            n += 1
            target = D*n*n+4
            a = isqrt(target)
            if a*a == target:
                continue
            k = a+int(a*a+a < target)
            d = distance(k, target)
            if d == best:
                raise Refine("direct scan")
            if d < best:
                best, winner = d, Pair(k, n)
        assert winner is not None
        yield j, winner


def before_cutoff(items, unit, m):
    # Only needed if the first forecast at h=8 misses.
    best, answer = S, None
    for item in items:
        x = item
        while x.a <= 0 or x.b <= 0:
            x = x*unit
        if x.b > m:
            continue
        while (y := x*unit).b <= m:
            x = y
        target = D*x.b*x.b+4
        if not (2*x.a-1)**2 < 4*target < (2*x.a+1)**2:
            continue
        d = distance(x.a, target)
        if d == best:
            raise Refine("before cutoff")
        if d < best:
            best, answer = d, x
    assert answer is not None
    return answer.gap()


def tables(misses):
    global D
    cycles, windows, products = [], [], {}
    broken = None
    for h, g, k, n, u, v in SETTINGS:
        D = h*h+4
        unit = Pair(u, v)
        items = candidates(Pair(k, n), unit, g)
        kept = recurring(items, unit)
        assert min(x.gap() for x in kept) == g
        if len({x.gap() for x in kept}) < 2:
            misses.append(("gap diversity", h))
        wins = [0]*len(kept)
        small = dict(scan())
        for j, i, guess in power_winners(kept, unit):
            if j <= 9:
                actual = small[j]
                agrees = int(actual == guess)
                windows.append([h, j, 4**j, actual.b, actual.a, actual.gap(),
                                guess.b, guess.a, guess.gap(), agrees])
                if not agrees:
                    misses.append(("early cycle", h, j))
            if 64 <= j <= 4096:
                wins[i] += 1
            if h == 8 and broken is None and j >= 9:
                if j == 9:
                    gap = small[j].gap()
                elif j < 64:
                    gap = before_cutoff(items, unit, 4**j)
                else:
                    gap = guess.gap()
                if gap != (23, 9, 5)[j % 3]:
                    broken = j, gap
                    if j != 9:
                        misses.append(("first break", j))
            if j >= 4096 and (h != 8 or broken):
                break
        assert sum(wins) == 4033

        unit_log = logarithm(unit)
        product = all_ratios = Pair(1)
        count, local, peaks = 0, [], []
        for index, x in enumerate(kept):
            y = kept[index+1] if index+1 < len(kept) else unit*kept[0]
            ratio = y/x
            assert Pair(1) < ratio
            all_ratios = all_ratios*ratio
            if x.gap() == g:
                product = product*ratio
                count += wins[index]
            peak = ratio.scaled(x.gap())/Pair(0, 2)
            peaks.append(peak)
            scaled = peak.scaled(10**9).floor()
            share = weight(ratio, unit_log, wins[index], misses, (h, index+1))
            local.append([h, index+1, len(items), len(kept), x.a, x.b,
                          x.norm(), x.gap(), y.a, y.b, scaled, share])
        assert all_ratios == unit
        W = weight(product, unit_log, count, misses, (h, "g"))
        products[h] = product
        if not Pair(F(3, 2)) < max(peaks) < Pair(3):
            misses.append(("upper limit", h))
        if h in (1, 2, 4) and not unit < product*product:
            misses.append(("above half", h))
        if h == 8 and not product*product*product < unit:
            misses.append(("below third", h))
        for row, hits in zip(local, wins, strict=True):
            cycles.append(row+[W, hits])
    if products[1] != Pair(products[4].a, 2*products[4].b):
        misses.append(("equal weights", 1, 4))
    assert len(windows) == 35 and broken
    return cycles, windows, broken


def main():
    global BITS, S, LOG2
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for BITS in (192, 384, 768):
        S = 1 << BITS
        LOG2 = small_log(F(2))
        misses = []
        try:
            cycles, windows, broken = tables(misses)
            break
        except Refine as why:
            print("unresolved at", BITS, "bits", why)
    else:
        raise SystemExit("Unresolved comparisons. Tables unchanged.")
    for name, fields, data in (
        ("cycles.csv", "h index candidates kept K N c gap next_K next_N peak weight W wins", cycles),
        ("windows.csv", "h j M n k gap cycle_n cycle_k cycle_gap match", windows),
    ):
        with (HERE / name).open("w", encoding="ascii", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(data)
    print("370 wrote", len(cycles), "recurring records and 35 windows at", BITS, "bits")
    print("first break at h=8, j", broken[0], "gap", broken[1])
    print(len(misses), "missed forecasts")
    for item in misses:
        print("miss", *item)


if __name__ == "__main__":
    main()
