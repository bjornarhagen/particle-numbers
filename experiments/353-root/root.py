"""353. Bound the movie and the reference separately in dyadic intervals."""
import csv
from dataclasses import dataclass
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
S = 1 << 320


def up(a, b):
    return -((-a)//b)


def integer_root(n, r):
    """Integer Newton iteration from above."""
    if r == 2:
        return isqrt(n)
    if r == 4:
        return isqrt(isqrt(n))
    x = 1 << up(n.bit_length(), r)
    while True:
        next_x = ((r-1)*x+n//x**(r-1))//r
        if next_x >= x:
            assert x**r <= n < (x+1)**r
            return x
        x = next_x


@dataclass(frozen=True, slots=True)
class Interval:
    lo: int
    hi: int

    def __add__(self, other):
        return Interval(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return Interval(self.lo-other.hi, self.hi-other.lo)

    def __mul__(self, other):
        assert self.lo >= 0 and other.lo >= 0
        return Interval(self.lo*other.lo//S, up(self.hi*other.hi, S))

    def __truediv__(self, other):
        assert other.lo > 0
        return Interval(self.lo*S//(other.hi if self.lo >= 0 else other.lo),
                        up(self.hi*S, other.lo if self.hi >= 0 else other.hi))

    def times(self, n):
        assert n >= 0
        return Interval(n*self.lo, n*self.hi)

    def sqrt(self):
        return Interval(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def distance(self):
        # Distance to the nearest integer changes by at most the interval width.
        x = self.lo % S
        value = min(x, S-x)
        width = self.hi-self.lo
        return Interval(max(0, value-width), min(S//2, value+width))

    def billionths(self):
        a, b = ((x*10**9+S//2)//S for x in (self.lo, self.hi))
        if a != b:
            raise ArithmeticError("Unresolved billionths")
        return a


def exact(n):
    return Interval(S*n, S*n)


def root(n, r):
    x = integer_root(n*S**r, r)
    return Interval(x, x+1)


ONE, TWO, QUARTER = exact(1), exact(2), Interval(S//4, S//4)


class Camera:
    """Set r in advance. Only the block's left endpoint sets the scale."""
    def __init__(self, x, r):
        beta = ONE/exact(r)
        a2 = (ONE+beta)/(TWO-beta)
        a, s = a2.sqrt(), (ONE+a2).sqrt()
        u = beta*(ONE-beta)*s*s*s/a2
        slope = beta+u/s
        intercept = ONE-slope+u*s
        scale = root(x, r)
        self.radius = a.times(x)
        self.position = slope*scale/exact(x)
        self.time = u*scale/a.times(2*x*x)
        self.reference = u*a*scale-intercept*scale
        self.g = beta*scale/exact(x)
        self.d = u*(s-a)*(s-a)/(a*beta*s)
        self.gamma = (ONE-beta)*(TWO-beta)*(ONE+beta)/exact(36)
        assert self.time.hi < S and self.time.lo > 0

    def phase(self, n, perturb=False):
        radius = self.radius+ONE if perturb else self.radius
        rate = radius.times(2)*((radius*radius+exact(n*n)).sqrt()-radius)
        return self.position.times(n)-self.time*rate-self.reference

    def see(self, phase):
        value = phase.distance()/self.g
        if value.hi <= QUARTER.lo:
            return True, value
        if value.lo > QUARTER.hi:
            return False, value
        raise ArithmeticError("Unresolved brightness comparison")


def scan(start, r):
    count = integer_root(start, 4)
    targets = set()
    k = 1
    while k**r < 2*start:
        if k**r >= start:
            targets.add(k**r)
        k += 1
    hits = extra = tested = 0
    high = low = None
    for j in range(count):
        x = start+j*start//count
        camera = Camera(x, r)
        for n in range(x, start+(j+1)*start//count):
            phase = camera.phase(n)
            yes, distance = camera.see(phase)
            tested += 1
            if n in targets:
                hits += yes
                margin = QUARTER-distance
            else:
                extra += yes
                margin = distance-QUARTER
            drift = (phase-root(n, r))/camera.g
            high = drift if high is None else Interval(max(high.lo, drift.lo),
                                                       max(high.hi, drift.hi))
            low = margin if low is None else Interval(min(low.lo, margin.lo),
                                                       min(low.hi, margin.hi))
    assert tested == start
    return start, r, count, len(targets), hits, extra, high.billionths(), low.billionths(), tested


def edges(r, j):
    n = 2**(r*j)
    x = n-integer_root(n, 4)**3+2*isqrt(n)
    assert x <= n < x+x//integer_root(x, 4)
    first = Camera(n, r)
    perturbed = first.phase(n, perturb=True)
    loss = (first.phase(n)-perturbed)/first.g
    start_yes, _ = first.see(perturbed)
    last = Camera(x, r)
    phase = last.phase(n)
    error = (phase-exact(2**j))/last.g
    edge_yes, _ = last.see(phase)
    values = [v.billionths() for v in (loss, first.d, error, last.gamma)]
    return (r, j, n, x, *values, int(start_yes), int(edge_yes))


def save(name, columns, rows, expected):
    assert len(rows) == expected
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def run():
    ranges, samples = [], []
    for r in (2, 3, 4):
        ranges.extend(scan(n, r) for n in (256, 623, 624, 4094, 4095, 4096, 65536))
        samples.extend(edges(r, j) for j in (8, 12, 16, 20))
    save("ranges.csv", "N r blocks powers hits false_yes max_error min_margin tested", ranges, 21)
    save("edges.csv", "r j n X loss D error gamma start_yes edge_yes", samples, 12)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
